use std::path::PathBuf;
use std::process::ExitCode;

use supalign::embed::Embeddings;
use supalign::fasta::{read_fasta, write_alignment};
use supalign::params::Params;
use supalign::pipeline::align;

const USAGE: &str =
    "usage: supalign <in.fasta> <out.afa> [--threads N] [--emb file.semb] [--set name=value]...";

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
    let mut params = Params::default();
    let mut emb_path: Option<PathBuf> = None;
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--threads" | "-t" => {
                let value = args.next().ok_or("--threads needs a value")?;
                threads = value.parse().map_err(|_| format!("bad thread count {value:?}"))?;
            }
            "--emb" => emb_path = Some(PathBuf::from(args.next().ok_or("--emb needs a file")?)),
            "--set" => params.set(&args.next().ok_or("--set needs name=value")?)?,
            "-h" | "--help" => {
                println!("{USAGE}");
                return Ok(());
            }
            _ => positional.push(arg),
        }
    }
    let [input, output] = positional.as_slice() else {
        return Err(USAGE.to_string());
    };
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .start_handler(|_| flush_denormals())
        .build_global()
        .map_err(|e| e.to_string())?;
    flush_denormals();
    let records = read_fasta(&PathBuf::from(input)).map_err(|e| e.to_string())?;
    let embeddings = match &emb_path {
        Some(path) => Some(Embeddings::read(path).map_err(|e| e.to_string())?),
        None => None,
    };
    let rows = align(&records, &params, embeddings.as_ref());
    write_alignment(&PathBuf::from(output), &records, &rows).map_err(|e| e.to_string())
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
