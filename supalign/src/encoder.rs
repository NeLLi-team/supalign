//! CPU inference of the distilled residue encoder.
//!
//! The encoder is an ESM-2 style transformer (pre-norm blocks, rotary position
//! encoding in attention, GELU feed-forward) followed by a head that maps each
//! residue to a unit vector. Two kinds of weight file exist: the distilled
//! student (`ml/student.py`, a linear head on the last layer) and the teacher
//! (`ml/export_teacher.py`, a learned mix of all layers and a two-layer head).
//! Sequences longer than the training window are embedded in overlapping
//! tiles and blended.

use crate::embed::Embeddings;
use crate::kernels::{self, PackedWeights};
use rayon::prelude::*;
use std::fs;
use std::io::{self, Read, Write};
use std::path::Path;

const MAGIC: &[u8; 8] = b"SESM\x02\0\0\0";
const MAGIC_PACKED: &[u8; 8] = b"SESP\x02\0\0\0";
const HEADER: usize = 44;
/// Token ids of the weight file: 20 amino acids, X, then these two.
const CLS: u8 = 21;
const EOS: u8 = 22;
const TOKENS: usize = 23;
/// Longest stretch of residues embedded in one pass, and the tile stride.
const WINDOW: usize = 1022;
const STRIDE: usize = 700;
const NORM_EPS: f32 = 1e-5;

/// A linear layer: `w` is the range of its weights in the flat buffer, in the
/// packed layout of `kernels::pack_weights`; `b` is the range of its bias.
#[derive(Clone, Copy)]
struct Linear {
    w: (usize, usize),
    b: (usize, usize),
    n_in: usize,
    n_out: usize,
}

/// A layer normalisation inside the flat weight buffer.
#[derive(Clone, Copy)]
struct Norm {
    gain: (usize, usize),
    bias: (usize, usize),
}

struct Block {
    norm1: Norm,
    q: Linear,
    k: Linear,
    v: Linear,
    o: Linear,
    norm2: Norm,
    ff1: Linear,
    ff2: Linear,
}

/// A range of the flat weight buffer.
type Range = (usize, usize);
/// A tensor of the weight file: its range, and `(n_in, n_out)` for a matrix.
type Tensor = (Range, Option<(usize, usize)>);

/// Sizes and constants from the file header.
#[derive(Clone, Copy)]
struct Shape {
    layers: usize,
    width: usize,
    heads: usize,
    ffn: usize,
    dim: usize,
    hidden: usize,
    n_mix: usize,
    scale: f32,
    null: f32,
}

/// Where every tensor lives in the flat buffer.
struct Model {
    table: (usize, usize),
    blocks: Vec<Block>,
    final_norm: Norm,
    mix: (usize, usize),
    head: Option<(Norm, Linear)>,
    project: Linear,
    /// Every tensor in file order.
    tensors: Vec<Tensor>,
    total: usize,
}

/// Hands out consecutive ranges of the flat buffer. Matrices take their
/// row-major size in a raw file and their packed size otherwise.
struct Layout {
    at: usize,
    packed: bool,
    tensors: Vec<Tensor>,
}

impl Layout {
    fn take(&mut self, count: usize) -> (usize, usize) {
        let range = (self.at, self.at + count);
        self.at += count;
        self.tensors.push((range, None));
        range
    }

    fn linear(&mut self, n_out: usize, n_in: usize) -> Linear {
        let count = if self.packed {
            kernels::packed_len(n_in, n_out)
        } else {
            n_out * n_in
        };
        let w = (self.at, self.at + count);
        self.at += count;
        self.tensors.push((w, Some((n_in, n_out))));
        Linear {
            w,
            b: self.take(n_out),
            n_in,
            n_out,
        }
    }

    fn norm(&mut self, width: usize) -> Norm {
        Norm {
            gain: self.take(width),
            bias: self.take(width),
        }
    }
}

impl Model {
    fn new(shape: &Shape, packed: bool) -> Self {
        let (width, ffn) = (shape.width, shape.ffn);
        let mut layout = Layout {
            at: 0,
            packed,
            tensors: Vec::new(),
        };
        let table = layout.take(TOKENS * width);
        let blocks: Vec<Block> = (0..shape.layers)
            .map(|_| Block {
                norm1: layout.norm(width),
                q: layout.linear(width, width),
                k: layout.linear(width, width),
                v: layout.linear(width, width),
                o: layout.linear(width, width),
                norm2: layout.norm(width),
                ff1: layout.linear(ffn, width),
                ff2: layout.linear(width, ffn),
            })
            .collect();
        let final_norm = layout.norm(width);
        let mix = layout.take(shape.n_mix);
        let (head, project) = if shape.hidden > 0 {
            let head = (layout.norm(width), layout.linear(shape.hidden, width));
            (Some(head), layout.linear(shape.dim, shape.hidden))
        } else {
            (None, layout.linear(shape.dim, width))
        };
        Self {
            table,
            blocks,
            final_norm,
            mix,
            head,
            project,
            total: layout.at,
            tensors: layout.tensors,
        }
    }
}

/// The flat weight buffer: owned, or a memory-mapped packed file.
enum Storage {
    Owned(Vec<f32>),
    Mapped(memmap2::Mmap),
}

impl Storage {
    fn floats(&self) -> &[f32] {
        match self {
            Storage::Owned(values) => values,
            Storage::Mapped(map) => {
                // SAFETY: the mapping is page-aligned and the header is a
                // multiple of four bytes, so the data is aligned for `f32`;
                // every bit pattern is a valid `f32`; `read` checked the size.
                let (prefix, floats, _) = unsafe { map[HEADER..].align_to::<f32>() };
                assert!(prefix.is_empty(), "weight data is not aligned");
                floats
            }
        }
    }
}

/// The loaded encoder.
pub struct Encoder {
    shape: Shape,
    width: usize,
    heads: usize,
    ffn: usize,
    dim: usize,
    scale: f32,
    null: f32,
    storage: Storage,
    table: (usize, usize),
    blocks: Vec<Block>,
    final_norm: Norm,
    /// Weights of the layer mix (input embeddings, then every layer), or
    /// empty to use the last layer alone.
    mix: (usize, usize),
    /// Layer norm and hidden layer of a two-layer head, if any.
    head: Option<(Norm, Linear)>,
    project: Linear,
}

impl Encoder {
    /// Read a weight file: a raw file from the Python exporters (its matrices
    /// are packed while loading), or a packed file from `write_packed`, which
    /// is memory-mapped and needs no load-time work.
    pub fn read(path: &Path) -> io::Result<Self> {
        let bad = |what: &str| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("{}: {what}", path.display()),
            )
        };
        let mut file = fs::File::open(path)?;
        let mut header = [0u8; HEADER];
        file.read_exact(&mut header)?;
        let packed = match &header[..8] {
            magic if magic == MAGIC_PACKED => true,
            magic if magic == MAGIC => false,
            _ => return Err(bad("not an encoder weight file of this version")),
        };
        let u32_at =
            |at: usize| u32::from_le_bytes(header[at..at + 4].try_into().unwrap()) as usize;
        let f32_at = |at: usize| f32::from_le_bytes(header[at..at + 4].try_into().unwrap());
        let shape = Shape {
            layers: u32_at(8),
            width: u32_at(12),
            heads: u32_at(16),
            ffn: u32_at(20),
            dim: u32_at(24),
            hidden: u32_at(28),
            n_mix: u32_at(32),
            scale: f32_at(36),
            null: f32_at(40),
        };
        if shape.n_mix != 0 && shape.n_mix != shape.layers + 1 {
            return Err(bad("layer mix does not cover every layer"));
        }
        let head_dim = shape.width.checked_div(shape.heads).unwrap_or(0);
        if shape.width == 0
            || shape.dim == 0
            || shape.ffn == 0
            || head_dim == 0
            || head_dim * shape.heads != shape.width
            || head_dim & 1 == 1
        {
            return Err(bad("invalid layer sizes in the header"));
        }
        if cfg!(not(target_endian = "little")) {
            return Err(bad("weight files need a little-endian machine"));
        }
        let size = file.metadata()?.len() as usize;
        // Bound the sizes before computing the layout, so that a corrupt
        // header cannot overflow the arithmetic or ask for a huge allocation.
        let limit = 1usize << 16;
        if [
            shape.layers,
            shape.width,
            shape.heads,
            shape.ffn,
            shape.dim,
            shape.hidden,
        ]
        .iter()
        .any(|&value| value > limit)
            || !shape.scale.is_finite()
            || !shape.null.is_finite()
        {
            return Err(bad("implausible sizes in the header"));
        }
        let model = Model::new(&shape, true);
        let storage = if packed {
            if size != HEADER + 4 * model.total {
                return Err(bad("weight file size does not match its header"));
            }
            // SAFETY: the file is opened read-only and mapped privately; the
            // model files are not modified while the program runs.
            Storage::Mapped(unsafe { memmap2::Mmap::map(&file)? })
        } else {
            let raw_model = Model::new(&shape, false);
            if size != HEADER + 4 * raw_model.total {
                return Err(bad("weight file size does not match its header"));
            }
            let mut raw = vec![0.0f32; raw_model.total];
            // SAFETY: the slice covers exactly the initialised `f32` buffer;
            // every bit pattern is a valid `f32` and `u8` has alignment 1.
            let bytes = unsafe {
                std::slice::from_raw_parts_mut(raw.as_mut_ptr().cast::<u8>(), 4 * raw_model.total)
            };
            file.read_exact(bytes)?;
            // Copy plain tensors and pack matrices, each into its own range.
            let mut values = vec![0.0f32; model.total];
            let mut targets: Vec<&mut [f32]> = Vec::with_capacity(model.tensors.len());
            let mut rest = values.as_mut_slice();
            for &((start, end), _) in &model.tensors {
                let (head, tail) = rest.split_at_mut(end - start);
                targets.push(head);
                rest = tail;
            }
            targets.into_par_iter().zip(&raw_model.tensors).for_each(
                |(target, &(range, matrix))| {
                    let source = &raw[range.0..range.1];
                    match matrix {
                        Some((n_in, n_out)) => kernels::pack_weights(source, n_in, n_out, target),
                        None => target.copy_from_slice(source),
                    }
                },
            );
            Storage::Owned(values)
        };
        Ok(Self {
            shape,
            width: shape.width,
            heads: shape.heads,
            ffn: shape.ffn,
            dim: shape.dim,
            scale: shape.scale,
            null: shape.null,
            storage,
            table: model.table,
            blocks: model.blocks,
            final_norm: model.final_norm,
            mix: model.mix,
            head: model.head,
            project: model.project,
        })
    }

    /// Write the packed form of the weights, which `read` memory-maps.
    ///
    /// The file is written under a temporary name and renamed, so an existing
    /// file at `path`, which may be the mapped source of this encoder, is
    /// replaced only when the new file is complete.
    pub fn write_packed(&self, path: &Path) -> io::Result<()> {
        let shape = &self.shape;
        let mut header = Vec::with_capacity(HEADER);
        header.extend_from_slice(MAGIC_PACKED);
        let sizes = [
            shape.layers,
            shape.width,
            shape.heads,
            shape.ffn,
            shape.dim,
            shape.hidden,
            shape.n_mix,
        ];
        for value in sizes {
            header.extend_from_slice(&(value as u32).to_le_bytes());
        }
        header.extend_from_slice(&shape.scale.to_le_bytes());
        header.extend_from_slice(&shape.null.to_le_bytes());
        let floats = self.storage.floats();
        // SAFETY: reads the initialised `f32` buffer as bytes.
        let bytes =
            unsafe { std::slice::from_raw_parts(floats.as_ptr().cast::<u8>(), 4 * floats.len()) };
        // The temporary file carries the process id and must not exist yet,
        // so neither the input nor any other file can be overwritten by it.
        let mut partial = path.as_os_str().to_owned();
        partial.push(format!(".{}.partial", std::process::id()));
        let partial = std::path::PathBuf::from(partial);
        let file = fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&partial)?;
        let mut file = io::BufWriter::new(file);
        let written = file
            .write_all(&header)
            .and_then(|()| file.write_all(bytes))
            .and_then(|()| file.flush())
            .and_then(|()| fs::rename(&partial, path));
        if written.is_err() {
            let _ = fs::remove_file(&partial);
        }
        written
    }

    /// The packed weights of a linear layer.
    fn weights(&self, layer: Linear) -> PackedWeights<'_> {
        PackedWeights {
            n_in: layer.n_in,
            n_out: layer.n_out,
            data: self.slice(layer.w),
        }
    }

    fn slice(&self, range: (usize, usize)) -> &[f32] {
        &self.storage.floats()[range.0..range.1]
    }

    /// `out = a x w^T + b` over all rows of `a`, rows split across threads.
    fn apply(&self, layer: Linear, a: &[f32], out: &mut [f32]) {
        let (packed, bias) = (self.weights(layer), self.slice(layer.b));
        out.par_chunks_mut(ROWS * layer.n_out)
            .zip(a.par_chunks(ROWS * layer.n_in))
            .for_each(|(o, x)| {
                kernels::matmul_packed(x, packed, bias, o);
            });
    }

    /// Layer normalisation of all rows, split across threads.
    fn normalise(&self, norm: Norm, x: &[f32], out: &mut [f32]) {
        let width = self.width;
        let (gain, bias) = (self.slice(norm.gain), self.slice(norm.bias));
        out.par_chunks_mut(ROWS * width)
            .zip(x.par_chunks(ROWS * width))
            .for_each(|(o, i)| {
                layer_norm(i, gain, bias, width, o);
            });
    }

    /// Embed every sequence (residue class codes `0..=20`).
    ///
    /// Sequences longer than the window are cut into overlapping tiles. All
    /// tiles go through the network together, one layer at a time, so that a
    /// layer's weights stay in the shared cache while every thread uses them.
    pub fn embed_all(&self, codes: &[Vec<u8>]) -> Embeddings {
        let mut tiles: Vec<Tile> = Vec::new();
        for (seq, residues) in codes.iter().enumerate() {
            let len = residues.len();
            if len <= WINDOW {
                tiles.push(Tile { seq, start: 0, len });
            } else {
                let last = len - WINDOW;
                tiles.extend((0..last).step_by(STRIDE).map(|start| Tile {
                    seq,
                    start,
                    len: WINDOW,
                }));
                tiles.push(Tile {
                    seq,
                    start: last,
                    len: WINDOW,
                });
            }
        }
        let width = self.width;
        let mut sums: Vec<Vec<f32>> = codes
            .iter()
            .map(|c| vec![0.0f32; c.len() * width])
            .collect();
        let mut weight_sums: Vec<Vec<f32>> = codes.iter().map(|c| vec![0.0f32; c.len()]).collect();
        // Batches bound the working memory; tiles are grouped in input order.
        let mut first = 0;
        while first < tiles.len() {
            let mut end = first;
            let mut tokens = 0;
            while end < tiles.len() && (end == first || tokens + tiles[end].len + 2 <= BATCH_TOKENS)
            {
                tokens += tiles[end].len + 2;
                end += 1;
            }
            let batch = &tiles[first..end];
            let states = self.hidden_batch(codes, batch);
            let mut row = 0;
            for tile in batch {
                for pos in 0..tile.len {
                    let weight = if codes[tile.seq].len() <= WINDOW {
                        1.0
                    } else {
                        ((pos + 1).min(tile.len - pos)).min(WINDOW - STRIDE) as f32
                    };
                    let at = (tile.start + pos) * width;
                    let source = &states[(row + pos) * width..(row + pos + 1) * width];
                    kernels::axpy(&mut sums[tile.seq][at..at + width], weight, source);
                    weight_sums[tile.seq][tile.start + pos] += weight;
                }
                row += tile.len;
            }
            first = end;
        }
        let vectors: Vec<Vec<f32>> = sums
            .par_iter_mut()
            .zip(&weight_sums)
            .map(|(states, weights)| {
                for (row, &weight) in states.chunks_exact_mut(width).zip(weights) {
                    if weight != 1.0 {
                        row.iter_mut().for_each(|v| *v /= weight);
                    }
                }
                let mut out = vec![0.0f32; weights.len() * self.dim];
                let project = self.weights(self.project);
                if let Some((norm, hidden)) = self.head {
                    // Two-layer head: layer norm, hidden layer, GELU, projection.
                    let mut normed = vec![0.0f32; states.len()];
                    layer_norm(
                        states,
                        self.slice(norm.gain),
                        self.slice(norm.bias),
                        width,
                        &mut normed,
                    );
                    let mut wide = vec![0.0f32; weights.len() * hidden.n_out];
                    kernels::matmul_packed(
                        &normed,
                        self.weights(hidden),
                        self.slice(hidden.b),
                        &mut wide,
                    );
                    kernels::gelu_in_place(&mut wide);
                    kernels::matmul_packed(&wide, project, self.slice(self.project.b), &mut out);
                } else {
                    kernels::matmul_packed(states, project, self.slice(self.project.b), &mut out);
                }
                for row in out.chunks_exact_mut(self.dim) {
                    let norm = row.iter().map(|v| v * v).sum::<f32>().sqrt().max(1e-12);
                    row.iter_mut().for_each(|v| *v /= norm);
                }
                out
            })
            .collect();
        Embeddings::new(self.dim, self.scale, self.null, vectors)
    }

    /// Final hidden states (after the last layer norm) of the residues of all
    /// tiles of a batch, concatenated: `total residues x width`.
    fn hidden_batch(&self, codes: &[Vec<u8>], tiles: &[Tile]) -> Vec<f32> {
        let (width, ffn) = (self.width, self.ffn);
        // Token rows of each tile: cls, residues, eos.
        let mut offsets = Vec::with_capacity(tiles.len() + 1);
        let mut total = 0;
        for tile in tiles {
            offsets.push(total);
            total += tile.len + 2;
        }
        offsets.push(total);
        let table = self.slice(self.table);
        let mut x = vec![0.0f32; total * width];
        for (tile, &offset) in tiles.iter().zip(&offsets) {
            let residues = &codes[tile.seq][tile.start..tile.start + tile.len];
            let ids = std::iter::once(CLS)
                .chain(residues.iter().copied())
                .chain(std::iter::once(EOS));
            for (row, id) in x[offset * width..].chunks_exact_mut(width).zip(ids) {
                row.copy_from_slice(&table[id as usize * width..(id as usize + 1) * width]);
            }
        }
        let longest = tiles.iter().map(|t| t.len + 2).max().unwrap_or(0);
        let rotary = Rotary::new(longest, width / self.heads);
        let mut normed = vec![0.0f32; total * width];
        let mut q = vec![0.0f32; total * width];
        let mut k = vec![0.0f32; total * width];
        let mut v = vec![0.0f32; total * width];
        let mut context = vec![0.0f32; total * width];
        // With a layer mix, the output is the weighted sum of the normalised
        // input of every block and of the final state.
        let mix = self.slice(self.mix);
        let mut mixed = if mix.is_empty() {
            Vec::new()
        } else {
            vec![0.0f32; total * width]
        };
        for (index, block) in self.blocks.iter().enumerate() {
            if !mix.is_empty() {
                add_normalised(&x, mix[index], width, &mut mixed);
            }
            // x += o(attention(norm1(x)))
            self.normalise(block.norm1, &x, &mut normed);
            self.apply(block.q, &normed, &mut q);
            self.apply(block.k, &normed, &mut k);
            self.apply(block.v, &normed, &mut v);
            self.attention(&q, &k, &v, &offsets, &rotary, &mut context);
            self.apply(block.o, &context, &mut normed);
            kernels::axpy(&mut x, 1.0, &normed);
            // x += ff2(gelu(ff1(norm2(x)))), in row chunks to keep the wide
            // intermediate small.
            let (gain, bias) = (self.slice(block.norm2.gain), self.slice(block.norm2.bias));
            let (w1, b1) = (self.weights(block.ff1), self.slice(block.ff1.b));
            let (w2, b2) = (self.weights(block.ff2), self.slice(block.ff2.b));
            x.par_chunks_mut(ROWS * width).for_each_init(
                || (Vec::<f32>::new(), Vec::<f32>::new()),
                |(narrow, wide), chunk| {
                    let rows = chunk.len() / width;
                    narrow.resize(rows * width, 0.0);
                    wide.resize(rows * ffn, 0.0);
                    layer_norm(chunk, gain, bias, width, narrow);
                    kernels::matmul_packed(narrow, w1, b1, wide);
                    kernels::gelu_in_place(wide);
                    kernels::matmul_packed(wide, w2, b2, narrow);
                    kernels::axpy(chunk, 1.0, narrow);
                },
            );
        }
        self.normalise(self.final_norm, &x, &mut normed);
        if !mix.is_empty() {
            add_normalised(&normed, mix[self.blocks.len()], width, &mut mixed);
            normed = mixed;
        }
        // Drop the cls and eos rows.
        let residues: usize = tiles.iter().map(|t| t.len).sum();
        let mut out = Vec::with_capacity(residues * width);
        for (tile, &offset) in tiles.iter().zip(&offsets) {
            out.extend_from_slice(&normed[(offset + 1) * width..(offset + 1 + tile.len) * width]);
        }
        out
    }

    /// Self-attention of every tile; `context` receives the mixed values.
    fn attention(
        &self,
        q: &[f32],
        k: &[f32],
        v: &[f32],
        offsets: &[usize],
        rotary: &Rotary,
        context: &mut [f32],
    ) {
        let (width, heads) = (self.width, self.heads);
        let head_dim = width / heads;
        let q_scale = (head_dim as f32).powf(-0.5);
        // One task per (tile, head); each writes the head's columns of its tile.
        let mut tasks: Vec<(usize, usize)> = Vec::new();
        for tile in 0..offsets.len() - 1 {
            tasks.extend((0..heads).map(|head| (tile, head)));
        }
        let results: Vec<Vec<f32>> = tasks
            .par_iter()
            .map_init(Scratch::default, |s, &(tile, head)| {
                let (first, tokens) = (offsets[tile], offsets[tile + 1] - offsets[tile]);
                let offset = head * head_dim;
                s.resize(tokens, head_dim);
                // Rotated queries row-major; rotated keys and the values one
                // row per head dimension, so the products run along rows of
                // `tokens` values.
                for t in 0..tokens {
                    let at = (first + t) * width + offset;
                    rotary.rotate(t, &q[at..at + head_dim], &mut s.rotated, q_scale);
                    s.q_head[t * head_dim..(t + 1) * head_dim].copy_from_slice(&s.rotated);
                    rotary.rotate(t, &k[at..at + head_dim], &mut s.rotated, 1.0);
                    for c in 0..head_dim {
                        s.k_t[c * tokens + t] = s.rotated[c];
                        s.v_t[c * tokens + t] = v[at + c];
                    }
                }
                // scores[r] = sum over c of q[r][c] * k_t[c], then a softmax.
                for r in 0..tokens {
                    let row = &mut s.probs[r * tokens..(r + 1) * tokens];
                    row.iter_mut().for_each(|value| *value = 0.0);
                    let q_row = &s.q_head[r * head_dim..(r + 1) * head_dim];
                    let mut c = 0;
                    while c + 4 <= head_dim {
                        let (k0, rest) = s.k_t[c * tokens..(c + 4) * tokens].split_at(tokens);
                        let (k1, rest) = rest.split_at(tokens);
                        let (k2, k3) = rest.split_at(tokens);
                        let coefficients = [q_row[c], q_row[c + 1], q_row[c + 2], q_row[c + 3]];
                        kernels::axpy4(row, coefficients, k0, k1, k2, k3);
                        c += 4;
                    }
                    while c < head_dim {
                        kernels::axpy(row, q_row[c], &s.k_t[c * tokens..(c + 1) * tokens]);
                        c += 1;
                    }
                    let top = row.iter().cloned().fold(f32::NEG_INFINITY, f32::max);
                    row.iter_mut().for_each(|value| *value -= top);
                    kernels::exp_in_place(row);
                    let inverse = 1.0 / row.iter().sum::<f32>();
                    row.iter_mut().for_each(|value| *value *= inverse);
                }
                let mut head_out = vec![0.0f32; tokens * head_dim];
                kernels::matmul_bt(&s.probs, &s.v_t, &[], tokens, head_dim, &mut head_out);
                head_out
            })
            .collect();
        for (&(tile, head), head_out) in tasks.iter().zip(&results) {
            let first = offsets[tile];
            let offset = head * head_dim;
            for (t, values) in head_out.chunks_exact(head_dim).enumerate() {
                let at = (first + t) * width + offset;
                context[at..at + head_dim].copy_from_slice(values);
            }
        }
    }
}

/// A window of one sequence.
struct Tile {
    seq: usize,
    start: usize,
    len: usize,
}

/// Rows per parallel task in the row-wise stages.
const ROWS: usize = 96;
/// Largest number of tokens that go through the network together.
const BATCH_TOKENS: usize = 48_000;

/// Per-thread buffers of the attention of one head.
#[derive(Default)]
struct Scratch {
    q_head: Vec<f32>,
    k_t: Vec<f32>,
    v_t: Vec<f32>,
    probs: Vec<f32>,
    rotated: Vec<f32>,
}

impl Scratch {
    fn resize(&mut self, tokens: usize, head_dim: usize) {
        for buffer in [&mut self.q_head, &mut self.k_t, &mut self.v_t] {
            buffer.resize(tokens * head_dim, 0.0);
        }
        self.probs.resize(tokens * tokens, 0.0);
        self.rotated.resize(head_dim, 0.0);
    }
}

/// Rotary position encoding: cosines and sines per position and frequency.
struct Rotary {
    half: usize,
    cos: Vec<f32>,
    sin: Vec<f32>,
}

impl Rotary {
    fn new(tokens: usize, head_dim: usize) -> Self {
        let half = head_dim / 2;
        let mut cos = vec![0.0f32; tokens * half];
        let mut sin = vec![0.0f32; tokens * half];
        for t in 0..tokens {
            for f in 0..half {
                let inv_freq = 1.0 / 10000f32.powf((2 * f) as f32 / head_dim as f32);
                let angle = t as f32 * inv_freq;
                cos[t * half + f] = angle.cos();
                sin[t * half + f] = angle.sin();
            }
        }
        Self { half, cos, sin }
    }

    /// `out = scale * (x * cos + rotate_half(x) * sin)` for position `t`,
    /// where `rotate_half` maps `(a, b)` halves to `(-b, a)`.
    #[inline]
    fn rotate(&self, t: usize, x: &[f32], out: &mut [f32], scale: f32) {
        let half = self.half;
        let cos = &self.cos[t * half..(t + 1) * half];
        let sin = &self.sin[t * half..(t + 1) * half];
        for f in 0..half {
            let (a, b) = (x[f], x[f + half]);
            out[f] = scale * (a * cos[f] - b * sin[f]);
            out[f + half] = scale * (b * cos[f] + a * sin[f]);
        }
    }
}

/// `out += weight * standardised rows of x` (zero mean, unit variance per row).
fn add_normalised(x: &[f32], weight: f32, width: usize, out: &mut [f32]) {
    out.par_chunks_mut(ROWS * width)
        .zip(x.par_chunks(ROWS * width))
        .for_each(|(o, i)| {
            for (row, target) in i.chunks_exact(width).zip(o.chunks_exact_mut(width)) {
                let mean = row.iter().sum::<f32>() / width as f32;
                let variance =
                    row.iter().map(|v| (v - mean) * (v - mean)).sum::<f32>() / width as f32;
                let scale = weight / (variance + NORM_EPS).sqrt();
                for (t, &v) in target.iter_mut().zip(row) {
                    *t += (v - mean) * scale;
                }
            }
        });
}

/// Layer normalisation of every row of `x` (rows of `width` values).
fn layer_norm(x: &[f32], gain: &[f32], bias: &[f32], width: usize, out: &mut [f32]) {
    for (row, target) in x.chunks_exact(width).zip(out.chunks_exact_mut(width)) {
        let mean = row.iter().sum::<f32>() / width as f32;
        let variance = row.iter().map(|v| (v - mean) * (v - mean)).sum::<f32>() / width as f32;
        let inverse = 1.0 / (variance + NORM_EPS).sqrt();
        for ((t, &v), (&g, &b)) in target.iter_mut().zip(row).zip(gain.iter().zip(bias)) {
            *t = (v - mean) * inverse * g + b;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Write a small random raw weight file: 2 layers, width 16, 4 heads.
    fn write_raw(path: &Path, hidden: usize, n_mix: usize) {
        let shape = Shape {
            layers: 2,
            width: 16,
            heads: 4,
            ffn: 32,
            dim: 8,
            hidden,
            n_mix,
            scale: 10.0,
            null: 2.0,
        };
        let model = Model::new(&shape, false);
        let mut state = 12345u64;
        let mut values: Vec<f32> = (0..model.total)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                ((state >> 40) as f32 / (1u64 << 24) as f32 - 0.5) * 0.6
            })
            .collect();
        // Layer mix weights are positive and sum to one.
        let (start, end) = model.mix;
        values[start..end]
            .iter_mut()
            .for_each(|v| *v = 1.0 / n_mix.max(1) as f32);
        let mut bytes = Vec::new();
        bytes.extend_from_slice(MAGIC);
        for size in [
            shape.layers,
            shape.width,
            shape.heads,
            shape.ffn,
            shape.dim,
            hidden,
            n_mix,
        ] {
            bytes.extend_from_slice(&(size as u32).to_le_bytes());
        }
        bytes.extend_from_slice(&shape.scale.to_le_bytes());
        bytes.extend_from_slice(&shape.null.to_le_bytes());
        for value in values {
            bytes.extend_from_slice(&value.to_le_bytes());
        }
        fs::write(path, bytes).unwrap();
    }

    #[test]
    fn raw_and_packed_files_give_the_same_unit_vectors() {
        let dir = std::env::temp_dir().join(format!("supalign-encoder-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        for (hidden, n_mix) in [(0usize, 0usize), (12, 3)] {
            let raw = dir.join(format!("model-{hidden}.sesm"));
            let packed = dir.join(format!("model-{hidden}.sesp"));
            write_raw(&raw, hidden, n_mix);
            let from_raw = Encoder::read(&raw).unwrap();
            from_raw.write_packed(&packed).unwrap();
            let from_packed = Encoder::read(&packed).unwrap();
            let codes = vec![vec![0u8, 5, 20, 7, 19, 3, 3, 11], vec![4u8, 4, 9]];
            let a = from_raw.embed_all(&codes);
            let b = from_packed.embed_all(&codes);
            for (x, y) in a.vectors.iter().zip(&b.vectors) {
                assert_eq!(x, y, "packed file changed the output");
                for row in x.chunks_exact(8) {
                    let norm: f32 = row.iter().map(|v| v * v).sum::<f32>().sqrt();
                    assert!((norm - 1.0).abs() < 1e-4, "row norm {norm}");
                }
            }
            assert_eq!(a.len_of(0), 8);
            assert_eq!(a.len_of(1), 3);
        }
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn long_sequences_are_tiled_and_blended() {
        let dir = std::env::temp_dir().join(format!("supalign-tiles-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let raw = dir.join("model.sesm");
        write_raw(&raw, 0, 0);
        let encoder = Encoder::read(&raw).unwrap();
        let long: Vec<u8> = (0..WINDOW + 300).map(|i| (i % 20) as u8).collect();
        let out = encoder.embed_all(std::slice::from_ref(&long));
        assert_eq!(out.len_of(0), long.len());
        assert!(out.vectors[0].iter().all(|v| v.is_finite()));
        // The first residues come from the first tile alone.
        let head = encoder.embed_all(&[long[..WINDOW].to_vec()]);
        let dim = 8;
        for (a, b) in out.vectors[0][..50 * dim]
            .iter()
            .zip(&head.vectors[0][..50 * dim])
        {
            assert!((a - b).abs() < 1e-4);
        }
        fs::remove_dir_all(&dir).unwrap();
    }
}
