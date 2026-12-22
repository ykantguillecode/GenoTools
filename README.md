<p align="center"><img src="assets/logo/genotools-256.png" width="128" alt="Logotipo de GenoTools"></p>

# GenoTools

Aplicación de escritorio para analizar y clonar secuencias de ADN, ARN y proteína. Escrita en Rust con [egui](https://github.com/emilk/egui). Interfaz en español e inglés. Su modelo de trabajo es el de SnapGene (mapa, secuencia, enzimas, features, primers e historial), con una paridad parcial que se detalla más abajo.

**Versión: 1.0.0-beta.1.** Es una beta: las funciones funcionan y tienen tests, pero parte de los modelos son reducidos y están declarados como tales en el código (comentarios `shortcut:`) y en la ayuda.

## Qué hace

- **Documentos:** mapa circular y lineal, vista de secuencia con anotaciones, búsqueda, traducción, ORFs, historial con deshacer, panel de información y varios documentos abiertos a la vez. Sesiones `.grsx`.
- **Enzimas de restricción:** sitios únicos y múltiples, digestiones, geles simulados (con marcadores y carriles de otros documentos) y metilación.
- **Clonación:** por restricción, Gibson, NEBuilder HiFi, In-Fusion, TA/GC, TOPO, Golden Gate, Gateway, hibridación de oligos, PCR, PCR de solapamiento y mutagénesis dirigida o silenciosa.
- **Primers:** diseño, Tm, dímeros y horquillas.
- **Estructura:** plegado de ADN y ARN (energía mínima y alternativas). El multibucle de ADN usa la Tabla S2 del suplemento de SantaLucia y Hicks (2004) y fuera de ella extrapola linealmente. El de ARN usa un modelo reducido de NNDB.
- **Secuenciación:** lectura de cromatogramas `.ab1`, FASTQ, consenso, informes y ensamblado de contigs.
- **Alineamientos:** múltiples (FASTA alineado, Clustal, PHYLIP) y de cDNA a genómico con intrones.
- **Otros:** guías CRISPR (SpCas9, NGG), marcos de lectura de fusiones, uso de codones, impresión de mapas y exportación a PDF/SVG.

**Formatos de entrada:** FASTA, GenBank, EMBL, GFF3, UniProt/Swiss-Prot, SnapGene `.dna`, ABI `.ab1`, FASTQ y alineamientos.

## Límites conocidos

- La paridad con SnapGene es parcial. La comparación está en [`docs/snapgene-parity-review.md`](docs/snapgene-parity-review.md).
- El plegado se limita a 3000 nt. Las alternativas solo se calculan hasta 450 nt en ADN y 400 nt en ARN. Un plegado de 3000 nt tarda del orden de un minuto, y se puede cancelar.
- Las energías del plegado de ADN se calculan a 37 °C con 1 M de NaCl, sin corrección de sal.
- La alineación de cDNA a genómico es reducida: genómico de hasta 200 kb en la interfaz.
- Hay 9 tests de snapshot gráficos que dependen de la máquina y fallan en la de desarrollo; no indican fallos de la aplicación.

## Compilar

Requiere Rust estable con soporte de la edición 2024 (1.85 o superior). En Linux hacen falta las bibliotecas de GTK y de ventanas:

```bash
sudo apt-get install -y libgtk-3-dev libwayland-dev libx11-xcb-dev libxkbcommon-dev \
  libxcb-render0-dev libxcb-shape0-dev libxcb-xfixes0-dev
cargo run --release
```

Las pruebas, en máquinas con poca memoria:

```bash
nice cargo test -j2 -- --test-threads=2
```

### Paquete `.deb`

```bash
packaging/build-deb.sh        # genera dist/genotools_1.0.0~beta.1_<arquitectura>.deb
sudo apt install ./dist/genotools_*.deb
```

El logo se regenera con `python3 packaging/make_logo.py` (necesita Pillow).

## Licencia

GenoTools es software libre bajo la **GNU General Public License, versión 3 o posterior** (GPL-3.0-or-later). El texto completo está en [`LICENSE`](LICENSE). Los datos de `assets/` son compatibles con la GPL; la fuente Inter se distribuye bajo la SIL Open Font License 1.1.

---

## English summary

GenoTools is a desktop application (Rust, egui) for analysing and cloning DNA, RNA and protein sequences, modelled on SnapGene's workflow: map, sequence, enzymes, features, primers and history. It covers restriction digests and simulated gels, restriction/Gibson/NEBuilder/In-Fusion/TA/TOPO/Golden Gate/Gateway cloning, PCR and mutagenesis, primer design, DNA/RNA folding, Sanger chromatogram and FASTQ analysis with contig assembly, multiple and cDNA-to-genomic alignments, and CRISPR guide search. The UI is available in Spanish and English.

This is **beta 1 (1.0.0-beta.1)**. Parity with SnapGene is partial and several models are deliberately reduced; see `docs/snapgene-parity-review.md`. Build with `cargo run --release`; package with `packaging/build-deb.sh`. Licensed under **GPL-3.0-or-later**.
