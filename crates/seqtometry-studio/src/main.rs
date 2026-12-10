mod agent;
mod agent_cli;
mod agent_mcp;
mod plot;
mod plot3d;
mod transition;
mod ui;

use anyhow::{Result, bail, ensure};
use seqtometry_studio::{input, library, preprocess, project, score, workflow};
use std::path::{Path, PathBuf};

fn prepare_command(args: &[std::ffi::OsString], vignette: bool) -> Result<()> {
    ensure!(
        args.len() >= 3,
        "Supply a 10x counts folder and an output path"
    );
    let mut options = preprocess::Options::default();
    let mut extra = args[3..].iter();
    while let Some(flag) = extra.next() {
        match flag.to_str() {
            Some("--seed") => {
                options.seed = extra
                    .next()
                    .and_then(|s| s.to_str())
                    .ok_or_else(|| anyhow::anyhow!("Supply an integer after --seed"))?
                    .parse()?
            }
            Some("--no-qc") if !vignette => options.qc = false,
            Some("--no-normalize") if !vignette => options.normalize = false,
            Some("--no-magic") if !vignette => options.magic = false,
            _ => bail!("Unknown preprocessing option {}", flag.to_string_lossy()),
        }
    }
    let input = Path::new(&args[1]);
    let output = Path::new(&args[2]);
    if vignette {
        workflow::PbmcWorkflow::from_counts(input, output, &options)
    } else {
        ensure!(
            !output.exists() && input::extension(output) == "seqstudio",
            "Choose a new .seqstudio file"
        );
        let project = workflow::prepare_counts(input, &options)?;
        project.save(output)
    }
}

fn run() -> Result<()> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    let mut capture = None;
    let mut paths: Vec<PathBuf> = args.iter().map(PathBuf::from).collect();
    match args.first().and_then(|a| a.to_str()) {
        Some("agent") => std::process::exit(agent_cli::dispatch(&args[1..])),
        Some("--version") => {
            println!("Seqtometry Studio {}", env!("CARGO_PKG_VERSION"));
            return Ok(());
        }
        Some("--help") => {
            println!(
                "Seqtometry Studio [MATRIX.csv|MATRIX.tsv|10X_FOLDER|PROJECT.seqstudio ...]\n\
                 seqtometry-studio --score INPUT GENESETS.gmt|GENESETS.tsv OUTPUT.csv [--raw]\n\
                 seqtometry-studio --preprocess 10X_FOLDER NEW.seqstudio [--no-qc] [--no-normalize] [--no-magic] [--seed N]\n\
                 seqtometry-studio --pbmc-vignette 10X_FOLDER NEW_RESULTS_DIRECTORY [--seed N]\n\
                 seqtometry-studio agent schema | example INPUT [NEW.csv] | run REQUEST.json|- | mcp-config | mcp"
            );
            return Ok(());
        }
        Some("--preprocess") => return prepare_command(&args, false),
        Some("--pbmc-vignette") => return prepare_command(&args, true),
        Some("--score") => {
            ensure!(
                args.len() == 4 || (args.len() == 5 && args[4] == "--raw"),
                "Usage: --score INPUT SIGNATURES OUTPUT.csv [--raw]"
            );
            return project::score_file(
                Path::new(&args[1]),
                Path::new(&args[2]),
                Path::new(&args[3]),
                args.len() == 4,
            );
        }
        Some("--check-interface") => {
            ensure!(
                args.len() >= 3,
                "Usage: --check-interface INPUT [INPUT ...] NEW.png"
            );
            let output = PathBuf::from(args.last().unwrap());
            ensure!(
                input::extension(&output) == "png" && !output.exists(),
                "Choose a new PNG file"
            );
            capture = Some(output);
            paths = args[1..args.len() - 1].iter().map(PathBuf::from).collect();
        }
        Some(opt) if opt.starts_with('-') => bail!("Unknown Studio option {opt}"),
        _ => {}
    }

    for p in &paths {
        ensure!(
            p.is_dir() || matches!(input::extension(p).as_str(), "csv" | "tsv" | "seqstudio"),
            "Unsupported file type. Choose an expression matrix or Studio project"
        );
    }
    let icon = image::load_from_memory(include_bytes!("../assets/Studio.png"))?.into_rgba8();
    let (width, height) = icon.dimensions();
    let icon = eframe::egui::IconData {
        rgba: icon.into_raw(),
        width,
        height,
    };
    let options = eframe::NativeOptions {
        viewport: eframe::egui::ViewportBuilder::default()
            .with_icon(icon)
            .with_inner_size([1320., 850.])
            .with_min_inner_size([960., 640.]),
        ..Default::default()
    };
    eframe::run_native(
        "Seqtometry Studio",
        options,
        Box::new(move |cc| Ok(Box::new(ui::Studio::new(cc, paths, capture)))),
    )
    .map_err(|e| anyhow::anyhow!("{e}"))
}
fn main() {
    if let Err(e) = run() {
        eprintln!("Seqtometry Studio: {e:#}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests;
