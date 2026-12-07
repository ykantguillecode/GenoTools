//! Envío de búsquedas al NCBI BLAST (Common URL API) y apertura de los resultados.

use std::sync::mpsc::{Receiver, channel};
use std::time::Duration;

const URL: &str = "https://blast.ncbi.nlm.nih.gov/Blast.cgi";
const TOOL: &str = "GenoTools";
/// El NCBI pide un correo de contacto; ponlo aquí si quieres enviarlo.
const EMAIL: Option<&str> = None;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BlastKind {
    Nucleotide,
    Protein,
}

impl BlastKind {
    pub fn program(self) -> &'static str {
        match self {
            BlastKind::Nucleotide => "blastn",
            BlastKind::Protein => "blastp",
        }
    }

    fn database(self) -> &'static str {
        match self {
            BlastKind::Nucleotide => "core_nt",
            BlastKind::Protein => "nr",
        }
    }
}

pub struct Submitted {
    pub rid: String,
    pub rtoe: u32,
}

pub struct BlastJob {
    pub rx: Receiver<Result<Submitted, String>>,
    pub label: String,
    pub kind: BlastKind,
    pub query_len: usize,
}

pub fn results_url(rid: &str) -> String {
    format!("{URL}?CMD=Get&RID={rid}")
}

/// Envía la búsqueda en un hilo y devuelve el canal por el que llegará el RID.
pub fn submit(kind: BlastKind, label: &str, query: &str) -> BlastJob {
    let (tx, rx) = channel();
    let fasta = format!(">{}\n{}", label.replace(['\n', '\r'], " "), query);
    let job_label = label.to_owned();
    let query_len = query.len();
    std::thread::spawn(move || {
        let _ = tx.send(put(kind, &fasta));
    });
    BlastJob {
        rx,
        label: job_label,
        kind,
        query_len,
    }
}

fn put(kind: BlastKind, fasta: &str) -> Result<Submitted, String> {
    let agent = ureq::AgentBuilder::new()
        .timeout(Duration::from_secs(30))
        .build();
    let mut form: Vec<(&str, &str)> = vec![
        ("CMD", "Put"),
        ("PROGRAM", kind.program()),
        ("DATABASE", kind.database()),
        ("QUERY", fasta),
        ("SHORT_QUERY_ADJUST", "true"),
        ("tool", TOOL),
    ];
    if let Some(e) = EMAIL {
        form.push(("email", e));
    }

    let body = agent
        .post(URL)
        .send_form(&form)
        .map_err(|e| {
            trf!(
                "could not contact NCBI: {e}",
                "no se pudo contactar con el NCBI: {e}"
            )
        })?
        .into_string()
        .map_err(|e| trf!("unreadable response: {e}", "respuesta ilegible: {e}"))?;

    let rid = field(&body, "RID").ok_or(tr!(
        "NCBI did not return a RID",
        "el NCBI no devolvió un RID"
    ))?;
    let rtoe = field(&body, "RTOE")
        .and_then(|v| v.parse().ok())
        .unwrap_or(0);
    Ok(Submitted { rid, rtoe })
}

/// Busca líneas del tipo `RID = XXXX` en la respuesta.
fn field(body: &str, key: &str) -> Option<String> {
    body.lines().find_map(|l| {
        let rest = l.trim().strip_prefix(key)?.trim_start().strip_prefix('=')?;
        let v = rest.trim();
        (!v.is_empty()).then(|| v.to_owned())
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_rid_and_rtoe() {
        let body = "<!--QBlastInfoBegin\n    RID = ABC123XYZ\n    RTOE = 18\nQBlastInfoEnd\n-->";
        assert_eq!(field(body, "RID").as_deref(), Some("ABC123XYZ"));
        assert_eq!(field(body, "RTOE").as_deref(), Some("18"));
        assert_eq!(field("nada", "RID"), None);
    }
}
