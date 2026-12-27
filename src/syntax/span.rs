/// A range of source text, as byte offsets. `end` is exclusive,
/// so `&source[span.start..span.end]` is the text it covers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Span {
    pub start: usize,
    pub end: usize,
}

impl Span {
    pub fn new(start: usize, end: usize) -> Self {
        Self { start, end }
    }
}

/// Converts a byte offset into a `(line, column)` pair for error messages.
///
/// Both count from 1. Columns count characters, not bytes.
/// `offset` may equal `source.len()`, which is the end of the file.
pub fn line_col(source: &str, offset: usize) -> (usize, usize) {
    let before = &source[..offset];
    let line = before.matches('\n').count() + 1;
    let line_start = before.rfind('\n').map_or(0, |newline| newline + 1);
    let column = before[line_start..].chars().count() + 1;
    (line, column)
}
