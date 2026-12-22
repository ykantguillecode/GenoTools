//! Lector secuencial sobre un buffer en memoria para los formatos binarios (Xdna, Gck).
//! Toda longitud leída del fichero se acota por lo que queda del buffer antes de usarse.

use super::ParseError;

pub(super) struct Reader<'a> {
    bytes: &'a [u8],
    pos: usize,
}

pub(super) fn format_error(msg: &str) -> ParseError {
    ParseError::Format {
        line: 0,
        msg: msg.to_owned(),
    }
}

pub(super) fn truncated() -> ParseError {
    format_error(tr!(
        "truncated or corrupt file",
        "archivo truncado o corrupto"
    ))
}

impl<'a> Reader<'a> {
    pub(super) fn new(bytes: &'a [u8]) -> Self {
        Self { bytes, pos: 0 }
    }

    pub(super) fn remaining(&self) -> usize {
        self.bytes.len() - self.pos
    }

    /// `n` bytes, o error si no quedan: nunca reserva memoria según `n`.
    pub(super) fn take(&mut self, n: usize) -> Result<&'a [u8], ParseError> {
        if n > self.remaining() {
            return Err(truncated());
        }
        let slice = &self.bytes[self.pos..self.pos + n];
        self.pos += n;
        Ok(slice)
    }

    pub(super) fn u8(&mut self) -> Result<u8, ParseError> {
        Ok(self.take(1)?[0])
    }

    pub(super) fn u16(&mut self) -> Result<u16, ParseError> {
        Ok(u16::from_be_bytes(self.take(2)?.try_into().unwrap()))
    }

    pub(super) fn u32(&mut self) -> Result<u32, ParseError> {
        Ok(u32::from_be_bytes(self.take(4)?.try_into().unwrap()))
    }

    /// Cadena Pascal con longitud de 1 byte.
    pub(super) fn pstring(&mut self) -> Result<String, ParseError> {
        let len = self.u8()? as usize;
        Ok(latin1(self.take(len)?))
    }

    /// Cadena Pascal con longitud de 4 bytes.
    pub(super) fn pstring32(&mut self) -> Result<String, ParseError> {
        let len = self.u32()? as usize;
        Ok(latin1(self.take(len)?))
    }
}

/// shortcut: los textos de estos programas son MacRoman/Latin-1; se leen como Latin-1, mejorar si aparecen acentos mal.
fn latin1(bytes: &[u8]) -> String {
    bytes.iter().map(|&b| char::from(b)).collect()
}

/// Secuencia de residuos: solo ASCII imprimible sin espacios, no vacía.
pub(super) fn residues(bytes: &[u8]) -> Result<String, ParseError> {
    if bytes.is_empty() {
        return Err(format_error(tr!(
            "the sequence is empty",
            "la secuencia está vacía"
        )));
    }
    if !bytes.iter().all(u8::is_ascii_graphic) {
        return Err(format_error(tr!(
            "the sequence contains invalid characters",
            "la secuencia contiene caracteres no válidos"
        )));
    }
    Ok(String::from_utf8_lossy(bytes).into_owned())
}
