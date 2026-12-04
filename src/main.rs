//! Command-line interface for `fdi` single-molecule footprinting tools.

/// CLI subcommands.
pub mod commands;

use anyhow::Result;
use clap::{Parser, Subcommand};
use env_logger::Env;
use fditools_lib::utils;
use log::error;

use crate::commands::cell_barcode::CellBarcode;
use crate::commands::methyl_extract::MethylExtractArgs;

/// Commands for generating per-base analysis.
#[derive(Parser)]
#[command(version, author, about, rename_all = "kebab-case")]
struct Args {
    #[command(subcommand)]
    subcommand: Subcmd,
}

#[derive(Subcommand)]
enum Subcmd {
    CellBarcode(CellBarcode),
    MethylExtract(MethylExtractArgs),
}

impl Subcmd {
    fn run(self) -> Result<()> {
        match self {
            Subcmd::CellBarcode(x) => x.run()?,
            Subcmd::MethylExtract(x) => x.run()?,
        }
        Ok(())
    }
}

fn main() {
    env_logger::Builder::from_env(Env::default().default_filter_or("info")).init();
    if let Err(err) = Args::parse().subcommand.run() {
        if utils::is_broken_pipe(&err) {
            std::process::exit(0);
        }
        error!("{err}");
        std::process::exit(1);
    }
}
