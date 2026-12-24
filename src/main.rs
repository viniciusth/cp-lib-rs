use std::{error::Error, path::PathBuf, str::FromStr};

use clap::{Parser, Subcommand, ValueEnum};
use clipboard::ClipboardProvider;
use komodo::{
    code::{
        stress::{run_brute_force, run_communication_stress, run_interactive_stress, run_stress},
        Question,
    },
    expand::FileExpand,
};

#[derive(Parser, Debug)]
#[command(
    name = "komodo",
    version = "0.1.0",
    about = "Komodo CLI for Rust Competitive Programming"
)]
struct KomodoCli {
    #[command(subcommand)]
    cmd: KomodoCliCommands,
}

#[derive(Subcommand, Debug)]
enum KomodoCliCommands {
    /// Expands a solution file into a submission file, saves to clipboard by default
    Expand {
        /// Solution file to expand
        #[arg(short, long, default_value = "a")]
        question: String,

        /// Output file, defaults to clipboard
        #[arg(short, long)]
        output: Option<PathBuf>,
    },
    /// Runs main of src/code/{question}.rs
    Code {
        /// Solution file to run
        #[arg(short, long, default_value = "a")]
        question: String,
    },
    /// Stress tests a solution until a generated case fails
    Stress {
        /// Solution file to stress test
        #[arg(short, long, default_value = "a")]
        question: String,

        /// What the solution is checked against
        #[arg(short, long, value_enum, default_value_t = StressMode::Brute)]
        mode: StressMode,

        /// Run only the case generated from this seed (printed when a test fails)
        #[arg(short, long)]
        seed: Option<u64>,
    },
    /// Runs the stress brute force solution on stdin
    Brute,
}

#[derive(ValueEnum, Clone, Copy, Debug)]
enum StressMode {
    /// Compare output with stress/brute_force.rs on cases from stress/generator.rs
    Brute,
    /// Talk to the judge in stress/interactive.rs
    Interactive,
    /// Run twice (two-pass problems) as described in stress/communication.rs
    Communication,
}

fn main() -> Result<(), Box<dyn Error + 'static>> {
    let args = KomodoCli::parse();
    match args.cmd {
        KomodoCliCommands::Expand { question, output } => {
            let question = Question::from_str(&question).unwrap();
            let expanded = FileExpand::expand_file(question.file_path())?;
            if let Some(output) = output {
                std::fs::write(output, expanded)?;
            } else {
                let mut ctx: clipboard::ClipboardContext = clipboard::ClipboardProvider::new()?;
                ctx.set_contents(expanded)?;
            }
        }
        KomodoCliCommands::Code { question } => Question::from_str(&question).unwrap().run()?,
        KomodoCliCommands::Stress {
            question,
            mode,
            seed,
        } => {
            let question = Question::from_str(&question).unwrap();
            match mode {
                StressMode::Brute => run_stress(question, seed),
                StressMode::Interactive => run_interactive_stress(question, seed),
                StressMode::Communication => run_communication_stress(question, seed),
            }
        }
        KomodoCliCommands::Brute => run_brute_force(),
    }
    Ok(())
}
