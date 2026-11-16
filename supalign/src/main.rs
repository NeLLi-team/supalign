use std::path::{Path, PathBuf};
use std::process::ExitCode;

use supalign::embed::Embeddings;
use supalign::encoder::Encoder;
use supalign::fasta::{read_fasta, write_alignment};
use supalign::pairbench::{self, read_refs};
use supalign::params::Params;
use supalign::pipeline::align;
use supalign::subst::encode;

const USAGE: &str = "usage:
  supalign <in.fasta> <out.afa> [--threads N]
           [--model enc.sesp | --emb file.semb | --embed-server socket]
           [--fast] [--params file] [--set name=value]...
  supalign embed <in.fasta> <out.semb> --model enc.sesm [--threads N]
  supalign pack <enc.sesm> <enc.sesp>     (packed model file: loads instantly)
  supalign pairbench <pairs.fasta> <pairs.ref.tsv> [--threads N] [--emb file.semb] [--set ...]
  supalign --version";

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("supalign: {message}");
            ExitCode::FAILURE
        }
    }
}

fn run() -> Result<(), String> {
    let mut positional: Vec<String> = Vec::new();
    let mut threads = 0usize;
    let mut overrides: Vec<String> = Vec::new();
    let mut fast = false;
    let mut params_path: Option<PathBuf> = None;
    let mut emb_path: Option<PathBuf> = None;
    let mut model_path: Option<PathBuf> = None;
    let mut server_socket: Option<PathBuf> = None;
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--threads" | "-t" => {
                let value = args.next().ok_or("--threads needs a value")?;
                threads = value
                    .parse()
                    .map_err(|_| format!("bad thread count {value:?}"))?;
            }
            "--model" => {
                model_path = Some(PathBuf::from(args.next().ok_or("--model needs a file")?))
            }
            "--embed-server" => {
                server_socket = Some(PathBuf::from(
                    args.next().ok_or("--embed-server needs a socket")?,
                ))
            }
            "--emb" => emb_path = Some(PathBuf::from(args.next().ok_or("--emb needs a file")?)),
            "--fast" => fast = true,
            "--params" => {
                params_path = Some(PathBuf::from(args.next().ok_or("--params needs a file")?))
            }
            "--set" => overrides.push(args.next().ok_or("--set needs name=value")?),
            "-h" | "--help" => {
                println!("{USAGE}");
                return Ok(());
            }
            "-V" | "--version" => {
                println!("supalign {}", env!("CARGO_PKG_VERSION"));
                return Ok(());
            }
            _ => positional.push(arg),
        }
    }
    // Settings, lowest to highest priority: built-in defaults for the scoring
    // mode, the settings file (explicit, or `<model>.params` beside the
    // model), then `--set` overrides.
    let mut params = Params::default();
    if emb_path.is_some() || model_path.is_some() || server_socket.is_some() {
        params.use_embedding_defaults();
    }
    let beside_model = model_path
        .as_ref()
        .map(|p| PathBuf::from(format!("{}.params", p.display())));
    let settings_file = params_path.or(beside_model.filter(|p| p.exists()));
    if let Some(path) = settings_file {
        let text =
            std::fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        params.apply_file(&text)?;
    }
    if fast {
        params.use_fast_preset();
    }
    for assignment in &overrides {
        params.set(assignment)?;
    }
    params.validate()?;
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .start_handler(|_| flush_denormals())
        .build_global()
        .map_err(|e| e.to_string())?;
    flush_denormals();
    let read_records = |path: &str| read_fasta(&PathBuf::from(path)).map_err(|e| e.to_string());
    // Embeddings come from a file, or from the encoder run on the input here.
    let embeddings_for =
        |records: &[supalign::fasta::Record]| -> Result<Option<Embeddings>, String> {
            if let Some(path) = &emb_path {
                return Embeddings::read(path).map(Some).map_err(|e| e.to_string());
            }
            let Some(path) = &model_path else {
                return Ok(None);
            };
            let encoder = Encoder::read(path).map_err(|e| e.to_string())?;
            let codes: Vec<Vec<u8>> = records.iter().map(|r| encode(&r.residues)).collect();
            Ok(Some(encoder.embed_all(&codes)))
        };
    match positional
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>()
        .as_slice()
    {
        ["pairbench", fasta, reference] => {
            let records = read_records(fasta)?;
            let embeddings = embeddings_for(&records)?;
            let refs = read_refs(&PathBuf::from(reference)).map_err(|e| e.to_string())?;
            println!(
                "{}",
                pairbench::run(&records, embeddings.as_ref(), &refs, &params)
            );
            Ok(())
        }
        ["pack", raw, packed] => {
            let same = match (std::fs::canonicalize(raw), std::fs::canonicalize(packed)) {
                (Ok(a), Ok(b)) => a == b,
                _ => false,
            };
            if same {
                return Err("pack: input and output are the same file".to_string());
            }
            let encoder = Encoder::read(&PathBuf::from(raw)).map_err(|e| e.to_string())?;
            encoder
                .write_packed(&PathBuf::from(packed))
                .map_err(|e| e.to_string())
        }
        ["embed", fasta, output] => {
            let records = read_records(fasta)?;
            let embeddings = embeddings_for(&records)?.ok_or("embed needs --model")?;
            embeddings
                .write(&PathBuf::from(output))
                .map_err(|e| e.to_string())
        }
        [input, output] => {
            let clock = std::time::Instant::now();
            let records = read_records(input)?;
            let embeddings = match &server_socket {
                Some(socket) => Some(embeddings_from_server(socket, input, output)?),
                None => embeddings_for(&records)?,
            };
            if params.verbose {
                eprintln!(
                    "[{:8.3} s] input and embeddings ready",
                    clock.elapsed().as_secs_f64()
                );
            }
            let rows = align(&records, &params, embeddings.as_ref())?;
            let written =
                write_alignment(&PathBuf::from(output), &records, &rows).map_err(|e| e.to_string());
            if params.verbose {
                eprintln!(
                    "[{:8.3} s] alignment written",
                    clock.elapsed().as_secs_f64()
                );
            }
            written
        }
        _ => Err(USAGE.to_string()),
    }
}

/// Ask a running `ml/embed_server.py` for the embeddings of `input`. The server
/// writes them to a temporary file beside `output`, which is read and removed.
/// The file name carries the process id and must not exist beforehand. A
/// request is one line with a tab between the two paths, so paths that
/// contain a tab or a line break are refused.
#[cfg(unix)]
fn embeddings_from_server(socket: &Path, input: &str, output: &str) -> Result<Embeddings, String> {
    use std::io::{BufRead, BufReader, Write};
    use std::os::unix::net::UnixStream;

    let absolute = |path: &str| -> Result<PathBuf, String> {
        std::path::absolute(path).map_err(|e| format!("{path}: {e}"))
    };
    let fasta = absolute(input)?;
    let target = PathBuf::from(format!(
        "{}.{}.semb",
        absolute(output)?.display(),
        std::process::id()
    ));
    if target.exists() {
        return Err(format!("{}: temporary file exists", target.display()));
    }
    let request = format!("{}\t{}", fasta.display(), target.display());
    if request.matches('\t').count() != 1 || request.contains(['\n', '\r']) {
        return Err("--embed-server: paths must not contain a tab or a line break".to_string());
    }
    let mut stream =
        UnixStream::connect(socket).map_err(|e| format!("{}: {e}", socket.display()))?;
    writeln!(stream, "{request}").map_err(|e| e.to_string())?;
    let mut reply = String::new();
    BufReader::new(&stream)
        .read_line(&mut reply)
        .map_err(|e| e.to_string())?;
    if reply.trim() != "ok" {
        return Err(format!("embedding server: {}", reply.trim()));
    }
    let embeddings = Embeddings::read(&target).map_err(|e| e.to_string());
    let _ = std::fs::remove_file(&target);
    embeddings
}

#[cfg(not(unix))]
fn embeddings_from_server(_: &Path, _: &str, _: &str) -> Result<Embeddings, String> {
    Err("--embed-server needs a Unix system".to_string())
}

/// Treat denormal floats as zero; they would slow the dynamic programmes by 100x.
fn flush_denormals() {
    #[cfg(target_arch = "x86_64")]
    #[allow(deprecated)]
    unsafe {
        use std::arch::x86_64::{_mm_getcsr, _mm_setcsr};
        // SAFETY: sets the flush-to-zero (bit 15) and denormals-are-zero (bit 6)
        // flags of this thread's MXCSR register; it changes no memory.
        _mm_setcsr(_mm_getcsr() | 0x8040);
    }
}
