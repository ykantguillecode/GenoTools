---
name: i18n-check
description: Busca texto de interfaz sin tr!/trf!/trn! en los archivos Rust cambiados y lo lista con archivo y línea.
disable-model-invocation: true
---

Revisa solo los archivos `.rs` cambiados (`git diff --name-only HEAD -- 'src/**/*.rs'` más los no rastreados).

1. Busca literales de cadena pasados a widgets de egui (`ui.label("…")`, `Button::new("…")`, `on_hover_text("…")`, `heading`, `RichText::new("…")`, títulos de ventana) que no estén dentro de `tr!`, `trf!` o `trn!`.
2. Ignora tests (`#[cfg(test)]`), identificadores, nombres de enzimas, secuencias y claves internas.
3. Comprueba que cada `tr!` tenga dos argumentos (inglés, español) y que el español no sea una copia del inglés salvo nombres propios.
4. Informa de cada hallazgo como `archivo:línea — texto` y no edites nada.
