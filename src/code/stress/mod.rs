use std::{
    any::Any,
    error::Error,
    io::{BufWriter, Cursor, Write},
    panic::{self, AssertUnwindSafe},
    sync::{
        mpsc::{self, Receiver},
        Arc, Mutex,
    },
    thread,
    time::Duration,
};

use rand::{rngs::StdRng, Rng, SeedableRng};
use similar::TextDiff;

use crate::library::io::{create_io, Scanner};

use super::Question;

pub mod brute_force;
pub mod communication;
pub mod generator;
pub mod interactive;
pub mod pipe;

use pipe::{pipe, PipeReader, PipeWriter, Transcript};

const STACK_SIZE: usize = 256 * 1024 * 1024;
/// How long a single solution run may take before it is reported as not terminating.
const SOLUTION_TIMEOUT: Duration = Duration::from_secs(10);

pub fn run_brute_force() {
    thread::Builder::new()
        .stack_size(200 * 1024 * 1024)
        .spawn(|| {
            let (input, output) = create_io();
            brute_force::solve(input, output).unwrap();
        })
        .unwrap()
        .join()
        .unwrap();
}

/// Result of running one case in interactive or communication mode.
pub struct Outcome {
    pub verdict: Result<(), String>,
    /// The interaction (or both runs' inputs/outputs), to show when the case fails.
    pub transcript: String,
}

fn panic_message(payload: Box<dyn Any + Send>) -> String {
    if let Some(s) = payload.downcast_ref::<&str>() {
        s.to_string()
    } else if let Some(s) = payload.downcast_ref::<String>() {
        s.clone()
    } else {
        "<non-string panic>".to_string()
    }
}

/// Runs `f` on its own big-stack thread, turning panics into `Err`. Collect with [`wait`].
fn spawn_guarded<T: Send + 'static>(
    f: impl FnOnce() -> Result<T, String> + Send + 'static,
) -> Receiver<Result<T, String>> {
    let (tx, rx) = mpsc::channel();
    thread::Builder::new()
        .stack_size(STACK_SIZE)
        .spawn(move || {
            let result = panic::catch_unwind(AssertUnwindSafe(f))
                .unwrap_or_else(|p| Err(format!("panicked: {}", panic_message(p))));
            let _ = tx.send(result);
        })
        .unwrap();
    rx
}

/// Waits for a [`spawn_guarded`] thread. A thread that never finishes is left running
/// (it can't be killed) and reported as an error.
fn wait<T>(rx: Receiver<Result<T, String>>) -> Result<T, String> {
    rx.recv_timeout(SOLUTION_TIMEOUT)
        .unwrap_or_else(|_| Err(format!("did not finish within {SOLUTION_TIMEOUT:?}")))
}

/// Runs `solve` against `interact` on one case. They are connected by pipes, so the
/// solution must flush after each query exactly like on the judge.
pub fn interact_once<S, F>(case: &[u8], solve: S, interact: F) -> Outcome
where
    S: FnOnce(Scanner<PipeReader>, BufWriter<PipeWriter>) -> Result<(), String> + Send + 'static,
    F: FnOnce(&[u8], &mut Scanner<PipeReader>, &mut BufWriter<PipeWriter>) -> Result<(), String>,
{
    let transcript = Transcript::new();
    let (to_solution, solution_in) = pipe("int> ", transcript.clone());
    let (solution_out, from_solution) = pipe("sol> ", transcript.clone());

    let solution =
        spawn_guarded(move || solve(Scanner::new(solution_in), BufWriter::new(solution_out)));

    let interactor = {
        let mut input = Scanner::new(from_solution);
        let mut output = BufWriter::new(to_solution);
        panic::catch_unwind(AssertUnwindSafe(|| interact(case, &mut input, &mut output)))
            .unwrap_or_else(|p| Err(format!("panicked: {}", panic_message(p))))
        // both pipe ends drop here, so a solution still reading gets EOF
    };
    let solution = wait(solution);

    let mut errors = vec![];
    if let Err(e) = interactor {
        errors.push(format!("interactor: {e}"));
    }
    if let Err(e) = solution {
        errors.push(format!("solution: {e}"));
    }
    Outcome {
        verdict: if errors.is_empty() {
            Ok(())
        } else {
            Err(errors.join("\n"))
        },
        transcript: transcript.take(),
    }
}

/// A `Write` that keeps its bytes somewhere the caller can still read after it is dropped.
#[derive(Clone, Default)]
pub struct Capture(Arc<Mutex<Vec<u8>>>);

impl Write for Capture {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.0.lock().unwrap().extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// Signatures of the functions in [`communication`].
pub type FirstInput = fn(&[u8], &mut Vec<u8>) -> Result<(), String>;
pub type SecondInput = fn(&[u8], &[u8], &mut Vec<u8>) -> Result<(), String>;
pub type Check = fn(&[u8], &[u8], &[u8]) -> Result<(), String>;

/// Runs a two-pass (communication) problem on one case.
pub fn communicate_once<S>(
    case: &[u8],
    solve: S,
    first_input: FirstInput,
    second_input: SecondInput,
    check: Check,
) -> Outcome
where
    S: FnOnce(Scanner<Cursor<Vec<u8>>>, BufWriter<Capture>) -> Result<(), String>
        + Clone
        + Send
        + 'static,
{
    let mut transcript = String::new();
    let mut section = |title: &str, body: &[u8]| {
        transcript.push_str(&format!(
            "=== {title} ===\n{}",
            String::from_utf8_lossy(body)
        ));
        if !body.ends_with(b"\n") {
            transcript.push('\n');
        }
    };
    let run_pass = |input: Vec<u8>| run_on(solve.clone(), input);

    let verdict = (|| {
        let mut input1 = vec![];
        first_input(case, &mut input1).map_err(|e| format!("first_input: {e}"))?;
        section("run 1 input", &input1);
        let output1 = run_pass(input1).map_err(|e| format!("run 1: {e}"))?;
        section("run 1 output", &output1);

        let mut input2 = vec![];
        second_input(case, &output1, &mut input2).map_err(|e| format!("between runs: {e}"))?;
        section("run 2 input", &input2);
        let output2 = run_pass(input2).map_err(|e| format!("run 2: {e}"))?;
        section("run 2 output", &output2);

        check(case, &output1, &output2).map_err(|e| format!("check: {e}"))
    })();

    Outcome {
        verdict,
        transcript,
    }
}

type Generator = fn(&mut StdRng, BufWriter<Capture>) -> Result<(), Box<dyn Error>>;

fn generate(gen: Generator, seed: u64) -> Vec<u8> {
    let case = Capture::default();
    gen(
        &mut StdRng::seed_from_u64(seed),
        BufWriter::new(case.clone()),
    )
    .unwrap();
    let bytes = std::mem::take(&mut *case.0.lock().unwrap());
    bytes
}

/// Generates cases (each from its own random seed) until `run_case` fails, then prints the
/// seed, the case and its transcript. With `seed`, runs only the case for that seed.
fn stress_loop(gen: Generator, fixed_seed: Option<u64>, run_case: impl Fn(&[u8]) -> Outcome) {
    let mut seeds = rand::thread_rng();
    let mut i = 1;
    loop {
        let seed = fixed_seed.unwrap_or_else(|| seeds.gen());
        print!("\rRunning test {i}");
        std::io::stdout().flush().unwrap();
        let case = generate(gen, seed);
        let outcome = run_case(&case);
        if let Err(e) = outcome.verdict {
            println!("\nTest {i} failed (seed {seed}, retry with --seed {seed})\n{e}");
            println!("\nInput:\n{}", String::from_utf8_lossy(&case));
            println!("{}", outcome.transcript);
            return;
        }
        if fixed_seed.is_some() {
            println!("\nTest with seed {seed} passed");
            println!("\nInput:\n{}", String::from_utf8_lossy(&case));
            println!("{}", outcome.transcript);
            return;
        }
        i += 1;
    }
}

/// Runs a [`spawn_guarded`] thread that feeds `input` to `solve` and returns what it printed.
fn run_on<S>(solve: S, input: Vec<u8>) -> Result<Vec<u8>, String>
where
    S: FnOnce(Scanner<Cursor<Vec<u8>>>, BufWriter<Capture>) -> Result<(), String> + Send + 'static,
{
    let out = Capture::default();
    let out2 = out.clone();
    wait(spawn_guarded(move || {
        solve(Scanner::new(Cursor::new(input)), BufWriter::new(out2))
    }))?;
    let bytes = std::mem::take(&mut *out.0.lock().unwrap());
    Ok(bytes)
}

/// `stress` (default mode): compares `question` with [`brute_force`] on [`generator`] cases.
pub fn run_stress(question: Question, seed: Option<u64>) {
    stress_loop(generator::generate_case, seed, |case| {
        let brute = run_on(
            |i, o| brute_force::solve(i, o).map_err(|e| e.to_string()),
            case.to_vec(),
        );
        let solution = run_on(
            move |i, o| question.run_solve(i, o).map_err(|e| e.to_string()),
            case.to_vec(),
        );
        let (brute, solution) = match (brute, solution) {
            (Err(e), _) => {
                return Outcome {
                    verdict: Err(format!("brute force: {e}")),
                    transcript: String::new(),
                }
            }
            (_, Err(e)) => {
                return Outcome {
                    verdict: Err(format!("solution: {e}")),
                    transcript: String::new(),
                }
            }
            (Ok(b), Ok(s)) => (
                String::from_utf8_lossy(&b).into_owned(),
                String::from_utf8_lossy(&s).into_owned(),
            ),
        };
        let diff = TextDiff::from_lines(&brute, &solution);
        Outcome {
            verdict: if diff.ratio() < 1.0 {
                Err("output differs from brute force".to_string())
            } else {
                Ok(())
            },
            transcript: diff
                .unified_diff()
                .header("brute force", "solution")
                .to_string(),
        }
    });
}

/// `stress --mode interactive`: plays `question` against [`interactive::interact`].
pub fn run_interactive_stress(question: Question, seed: Option<u64>) {
    stress_loop(interactive::generate_case, seed, |case| {
        let mut outcome = interact_once(
            case,
            move |input, output| question.run_solve(input, output).map_err(|e| e.to_string()),
            interactive::interact,
        );
        outcome.transcript = format!("Interaction:\n{}", outcome.transcript);
        outcome
    });
}

/// `stress --mode communication`: runs `question` twice as described in [`communication`].
pub fn run_communication_stress(question: Question, seed: Option<u64>) {
    stress_loop(communication::generate_case, seed, |case| {
        communicate_once(
            case,
            move |input, output| question.run_solve(input, output).map_err(|e| e.to_string()),
            communication::first_input,
            communication::second_input,
            communication::check,
        )
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::BufRead;

    // Toy interactive problem: guess a hidden x in [1, 100]; "? y" answers "<" or ">=".
    fn guess_judge<I: BufRead, O: Write>(
        case: &[u8],
        input: &mut Scanner<I>,
        output: &mut BufWriter<O>,
    ) -> Result<(), String> {
        let x = Scanner::new(case).i64();
        loop {
            match input.string().as_str() {
                "?" => {
                    let y = input.i64();
                    writeln!(output, "{}", if x < y { "<" } else { ">=" }).unwrap();
                    output.flush().unwrap();
                }
                "!" => {
                    let y = input.i64();
                    return if y == x {
                        Ok(())
                    } else {
                        Err(format!("answered {y}, x = {x}"))
                    };
                }
                t => return Err(format!("unexpected {t}")),
            }
        }
    }

    fn guess_solution<I: BufRead, O: Write>(
        mut input: Scanner<I>,
        mut output: BufWriter<O>,
        off_by_one: bool,
    ) -> Result<(), String> {
        let (mut lo, mut hi) = (1, 100); // x in [lo, hi]
        while lo < hi {
            let mid = (lo + hi + 1) / 2;
            writeln!(output, "? {mid}").unwrap();
            output.flush().unwrap();
            if input.string() == "<" {
                hi = mid - 1;
            } else {
                lo = mid;
            }
        }
        writeln!(output, "! {}", lo + off_by_one as i64).unwrap();
        Ok(())
    }

    #[test]
    fn interactive_accepts_correct_solution() {
        let outcome = interact_once(b"37", |i, o| guess_solution(i, o, false), guess_judge);
        assert!(outcome.verdict.is_ok(), "{:?}", outcome.verdict);
        assert!(outcome.transcript.contains("sol> ! 37"));
        assert!(outcome.transcript.contains("int> >="));
    }

    #[test]
    fn interactive_reports_wrong_answer() {
        let outcome = interact_once(b"37", |i, o| guess_solution(i, o, true), guess_judge);
        assert_eq!(
            outcome.verdict,
            Err("interactor: answered 38, x = 37".to_string())
        );
    }

    #[test]
    fn interactive_reports_missing_flush_instead_of_hanging() {
        let outcome = interact_once(
            b"37",
            |mut input: Scanner<PipeReader>, mut output: BufWriter<PipeWriter>| {
                writeln!(output, "? 50").unwrap(); // no flush
                input.string();
                Ok(())
            },
            guess_judge,
        );
        let err = outcome.verdict.unwrap_err();
        assert!(err.contains("Idleness limit exceeded"), "{err}");
    }

    #[test]
    fn interactive_reports_solution_crash() {
        let outcome = interact_once(
            b"37",
            |_: Scanner<PipeReader>, _: BufWriter<PipeWriter>| -> Result<(), String> {
                panic!("boom")
            },
            guess_judge,
        );
        let err = outcome.verdict.unwrap_err();
        assert!(err.contains("solution: panicked: boom"), "{err}");
    }

    // Toy communication problem from `communication.rs`: echo x through the second run.
    fn echo_solution(
        mut input: Scanner<Cursor<Vec<u8>>>,
        mut output: BufWriter<Capture>,
        broken: bool,
    ) -> Result<(), String> {
        let pass = input.string();
        let x = input.usize();
        match pass.as_str() {
            "first" => writeln!(output, "{}", x * 2),
            _ => writeln!(output, "{}", if broken { x } else { x / 2 }),
        }
        .unwrap();
        Ok(())
    }

    #[test]
    fn communication_accepts_correct_solution() {
        let outcome = communicate_once(
            b"21",
            |i, o| echo_solution(i, o, false),
            communication::first_input,
            communication::second_input,
            communication::check,
        );
        assert!(outcome.verdict.is_ok(), "{:?}", outcome.verdict);
        assert!(outcome
            .transcript
            .contains("=== run 2 input ===\nsecond\n42\n"));
    }

    #[test]
    fn communication_reports_wrong_answer() {
        let outcome = communicate_once(
            b"21",
            |i, o| echo_solution(i, o, true),
            communication::first_input,
            communication::second_input,
            communication::check,
        );
        assert_eq!(
            outcome.verdict,
            Err("check: expected 21, got \"42\"".to_string())
        );
    }
}
