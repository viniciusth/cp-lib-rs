//! In-memory pipes connecting a solution and an interactor running on different threads.
//! Every line written through a pipe is also appended to a shared [`Transcript`].

use std::{
    io::{self, BufRead, Read, Write},
    sync::{
        mpsc::{self, Receiver, RecvTimeoutError, Sender},
        Arc, Mutex,
    },
    time::Duration,
};

/// How long a reader waits for data before giving up ("Idleness limit exceeded").
pub const IDLE_TIMEOUT: Duration = Duration::from_secs(5);

/// The interleaved log of everything sent in both directions, in the order it was sent.
#[derive(Clone, Default)]
pub struct Transcript(Arc<Mutex<String>>);

impl Transcript {
    pub fn new() -> Self {
        Self::default()
    }

    fn push_line(&self, tag: &str, line: &[u8], suffix: &str) {
        let mut log = self.0.lock().unwrap();
        log.push_str(tag);
        log.push_str(&String::from_utf8_lossy(line));
        log.push_str(suffix);
        log.push('\n');
    }

    pub fn take(&self) -> String {
        std::mem::take(&mut *self.0.lock().unwrap())
    }
}

/// Write end. Data reaches the reader on every `write` call, so wrap it in a `BufWriter`
/// and data is delivered when that is flushed, just like a real stdout.
pub struct PipeWriter {
    tx: Sender<Vec<u8>>,
    tag: &'static str,
    transcript: Transcript,
    pending: Vec<u8>,
}

impl Write for PipeWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.pending.extend_from_slice(buf);
        while let Some(p) = self.pending.iter().position(|&b| b == b'\n') {
            let line: Vec<u8> = self.pending.drain(..=p).collect();
            self.transcript
                .push_line(self.tag, &line[..line.len() - 1], "");
        }
        // If the reader is gone (the other side exited), drop the data like a closed stream.
        let _ = self.tx.send(buf.to_vec());
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl Drop for PipeWriter {
    fn drop(&mut self) {
        if !self.pending.is_empty() {
            let pending = std::mem::take(&mut self.pending);
            self.transcript
                .push_line(self.tag, &pending, "  <no trailing newline>");
        }
    }
}

/// Read end. Returns EOF once the writer is dropped and panics after [`IDLE_TIMEOUT`]
/// without data, so a deadlock turns into an error instead of a hang.
pub struct PipeReader {
    rx: Receiver<Vec<u8>>,
    buf: Vec<u8>,
    pos: usize,
}

impl BufRead for PipeReader {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        while self.pos >= self.buf.len() {
            match self.rx.recv_timeout(IDLE_TIMEOUT) {
                Ok(chunk) => {
                    self.buf = chunk;
                    self.pos = 0;
                }
                Err(RecvTimeoutError::Disconnected) => return Ok(&[]),
                Err(RecvTimeoutError::Timeout) => {
                    panic!("Idleness limit exceeded: no input for {IDLE_TIMEOUT:?}")
                }
            }
        }
        Ok(&self.buf[self.pos..])
    }

    fn consume(&mut self, amt: usize) {
        self.pos += amt;
    }
}

impl Read for PipeReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        let available = self.fill_buf()?;
        let n = available.len().min(out.len());
        out[..n].copy_from_slice(&available[..n]);
        self.consume(n);
        Ok(n)
    }
}

/// Creates a pipe whose lines are logged to `transcript` prefixed with `tag`.
pub fn pipe(tag: &'static str, transcript: Transcript) -> (PipeWriter, PipeReader) {
    let (tx, rx) = mpsc::channel();
    (
        PipeWriter {
            tx,
            tag,
            transcript,
            pending: Vec::new(),
        },
        PipeReader {
            rx,
            buf: Vec::new(),
            pos: 0,
        },
    )
}
