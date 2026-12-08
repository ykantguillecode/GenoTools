# Huecos funcionales frente a SnapGene y MEGA 12

Revisión del 2026-12-08 sobre `dev`. Solo lectura. Cada "no existe" se comprobó con grep sobre `src/`.
Esfuerzo: S = días, M = 1-2 semanas, L = más.

## 1. Qué hay hoy (verificado en código)

- Visor y edición: vista de secuencia y mapa circular/lineal, minimapa, selección con longitud, GC y Tm, deshacer/rehacer, copiar 5'→3' o complemento o aminoácidos, extraer a documento nuevo (`ui/sequence_viewer.rs`, `ui/mapview.rs`, `ui/status_bar.rs`, `model/edit.rs`, `ui/feature_menu.rs`).
- Features: editor, arrastre, biblioteca de 53 entradas (`assets/features/common_features.json`) más JSON del usuario, detección automática (`features/library.rs`, `features/matcher.rs`).
- Enzimas y gel: ~110 enzimas en el binario incluyendo tipo IIS, filtros por número de cortes, gel con 6 marcadores y 4 agarosas, carril sin digerir, carriles de PCR, gel a PNG (`analysis/restriction.rs`, `analysis/gel.rs`, `ui/digest_ui.rs`).
- Primers y PCR: sitios exactos y aproximados con protección del 3', colas 5', diseño de parejas, simulación con motivos de rechazo, producto como documento (`analysis/anneal.rs`, `analysis/primer_design.rs`, `analysis/pcr.rs`, `analysis/tails.rs`).
- ORF y traducción: 6 marcos con puntuación, más de 25 códigos NCBI, traducción y masa de CDS (`analysis/orf.rs`, `analysis/genetic_code.rs`, `analysis/codons.rs`).
- Ensamblaje: solapamiento y overlap extension PCR con primers internos y externos; solo fragmentos y productos lineales (`analysis/overlap.rs`, `ui/assembly_page.rs`).
- Alineamiento: parejas global/local/semiglobal, MSA progresivo con árbol guía UPGMA, conservación, consenso; exporta FASTA, Clustal, PHYLIP, Newick (`analysis/alignment.rs`, `analysis/msa.rs`, `ui/msa_results_page.rs`).
- Sanger: lectura .ab1, cromatograma editable, consenso de una pareja F/R con recorte de Mott (`formats/abi.rs`, `ui/chromatogram_viewer.rs`, `analysis/sequencing/accumulator.rs`).
- NGS: control de calidad FASTQ y .gz, consenso de amplicón, exporta CSV, Markdown, FASTA (`analysis/sequencing/*`).
- BLAST: blastn y blastp en NCBI; los resultados se abren en el navegador (`services/blast.rs`).
- Formatos: importa FASTA, GenBank, .dna (features y primers), ab1; exporta FASTA y GenBank (`formats/*`, `export.rs`).
- Sesión: `.grsx`, recuperación, copias versionadas, procedencia, informe Markdown (`session/*`, `report.rs`).

Filogenia: solo el árbol guía UPGMA del MSA.

## 2. Fuentes

- SnapGene, funciones: https://www.snapgene.com/features
- Alinear lecturas Sanger a una referencia: https://support.snapgene.com/hc/en-us/articles/10384298841364
- Ensamblar contigs (CAP3): https://support.snapgene.com/hc/en-us/articles/10384334366484
- Exportar mapa como imagen: https://support.snapgene.com/hc/en-us/articles/10384281303700-Export-a-DNA-RNA-or-Protein-Map-as-an-Image
- Propiedades de proteína: https://support.snapgene.com/hc/en-us/articles/10384056505620-Show-Protein-Properties
- Gráfico de %GC: https://help.snapgene.com/m/user_guide/l/1303131-show-a-plot-of-gc-content
- MEGA 12: https://www.megasoftware.net/ (distancias, ML, bootstrap adaptativo, editor de alineamiento y trazas)
- MEGA, alineamiento por codones, ayuda v7: https://www.megasoftware.net/web_help_7/aligning_coding_sequences_via_protein_sequences.htm
- GeneStudio: el dominio oficial está a la venta y no hay documentación en línea. Solo la tabla de GENEWIZ lo cita como visor gratuito de cromatogramas (https://www.genewiz.com/Public/Resources/Tools-for-Viewing-Sequencing-Data). Referencia débil; la comparación se apoya en SnapGene y MEGA.

## 3. Huecos dentro de áreas existentes

| # | Hueco | Referencia | Hoy | Valor | Esf. | Riesgo |
|---|---|---|---|---|---|---|
| G1 | Dímeros y horquillas de primers | SnapGene: estructuras secundarias de oligos | `primer_designer.rs:173` admite que no los evalúa; `tm.rs` solo marca autocomplementariedad | Alto: causa habitual de PCR fallida | S-M | Un ΔG simplificado da falsa seguridad; presentar como aviso |
| G2 | pI, ε280 y masa media/monoisotópica | SnapGene Protein Properties | solo `protein_kda` en `analysis/codons.rs:53` | Alto para purificación y A280 | S | Fijar y citar los pKa usados |
| G3 | Exportar el mapa como imagen | SnapGene a PNG, SVG, PDF | solo el gel (`digest_ui.rs:325-370`); mapview no exporta | Alto: figuras para informes | S (PNG), M (SVG) | La captura depende del tamaño de ventana |
| G4 | Alinear lecturas Sanger a una referencia, con trazas y saltos entre discrepancias | SnapGene Align Sanger Reads | alineamiento genérico por parejas y consenso de una sola pareja F/R | Muy alto: comprobar un clon o una mutagénesis | M-L | Origen circular; rendimiento con muchas lecturas |
| G5 | Contig de más de dos lecturas | SnapGene Assemble Contigs (CAP3) | `accumulator.rs:577` solo parejas | Medio-alto para insertos de >1 kb | M | Heurística de ensamblaje |
| G6 | Producto circular en el ensamblaje | SnapGene Gibson, NEBuilder, In-Fusion | `overlap.rs:177` rechaza circulares; `:688` fija producto lineal | Alto: puente a la clonación por homología | M | Features que cruzan el cierre |
| G7 | Matriz de identidad o distancia p del MSA | MEGA, distance methods | `msa.rs` calcula identidades para el UPGMA pero no las muestra | Medio | S | Ninguno |
| G8 | Exportar primers en GenBank (`primer_bind`) y lista CSV para pedirlos | SnapGene exporta anotaciones y primers | `export.rs:21` solo recibe `Sequence`; se pierden los primers y se avisa (`documents.rs:369`) | Medio-alto | S | Conservar la hebra al reimportar |
| G9 | Gráfico de %GC a lo largo de la secuencia | SnapGene, plot of GC content | `ui/charts.rs` solo se usa en secuenciación | Medio | S | Ninguno |
| G10 | Traducción de toda la secuencia o la selección en 1/3/6 marcos y traducción inversa | SnapGene, whole-sequence translations, reverse translate | solo se traducen features y ORF | Medio | S-M | Espacio en la vista |
| G11 | Complemento inverso del documento y nuevo origen en circulares | SnapGene, edición general | `model/edit.rs:29` solo se usa en un test; no hay orden de origen | Medio: habitual al importar plásmidos | S-M | Remapear features y primers |
| G12 | Metilación (Dam/Dcm/CpG) y conjuntos de enzimas por proveedor o propios | SnapGene, methylation sensitivity y enzyme sets | tabla fija en `restriction.rs:10`; filtros solo por número de cortes (`seqview.rs:46`) | Medio: evita digestiones que no cortan | M-L | Datos deben venir de REBASE y mantenerse |
| G13 | Mutagénesis dirigida como flujo propio | SnapGene, primer-directed y silent mutagenesis | el motor ya sirve: `pcr.rs:495-505` mete las bases del primer en el producto; falta la interfaz que proponga el cambio | Medio-alto | M | Verificar el resultado frente a la plantilla |
| G14 | Alineamiento por codones (traducir, alinear, retrotraducir) | MEGA, align by ClustalW (codons) | `msa.rs` alinea nucleótidos o proteínas, nunca por codones | Medio en filogenia de genes | M | Marco de lectura y huecos no múltiplos de 3 |

## 4. Áreas nuevas (una línea cada una, sin detalle)

- Filogenia real: Neighbor-Joining y máxima verosimilitud con bootstrap (MEGA).
- Clonación por restricción y ligación, Golden Gate, Gateway, TA/GC y TOPO; ya planificadas como fases 6-8 en `todo`.
- Historial gráfico de la construcción al estilo de SnapGene (hay procedencia en `model/provenance.rs`, pero no vista).
- Estructura secundaria de ssDNA/ssRNA.
- Uso de codones y optimización (`codon usage`).
- Importar más formatos de terceros (EMBL, ApE, Vector NTI, Clone Manager).

## 5. Recomendado a continuación (máximo 8, por valor/esfuerzo)

1. G2 pI y ε280 (S)
2. G3 exportar el mapa a PNG reutilizando la captura del gel (S)
3. G7 matriz de identidad del MSA (S)
4. G9 gráfico de %GC (S)
5. G8 primers en GenBank y CSV (S)
6. G1 dímeros y horquillas (S-M)
7. G13 interfaz de mutagénesis dirigida sobre el motor de PCR (M)
8. G4 alinear lecturas Sanger a una referencia (M-L; el de mayor valor real)

## 6. Lo que hoy está roto o engaña

1. `analysis/gel.rs:227`: la etiqueta del carril combinado es `"All"` sin traducir; en español aparece en inglés.
2. `analysis/gel.rs` + `digest_ui.rs:576`: el carril sin digerir de un plásmido circular dibuja una sola banda de n pb con la movilidad de un fragmento lineal (`digest.rs:14` devuelve la molécula entera y `y_of` ignora `LaneKind`). En un gel real el plásmido superenrollado no corre ahí. Engaña a quien compara con un gel propio.
3. `digest_ui.rs:467`: al guardar el gel se intersecta su rectángulo con `clip_rect`, así que si está parcialmente desplazado el PNG sale recortado y el mensaje dice igualmente "Gel guardado en…". Solo avisa cuando queda totalmente fuera.
4. `ui/msa_results_page.rs:1051`: la exportación PHYLIP corta los nombres a 10 caracteres sin resolver duplicados; dos secuencias con prefijo común salen con el mismo nombre y rompen la importación en MEGA o PHYLIP.
5. `ui/msa_results_page.rs:142` y `193`: se exporta como Newick el árbol guía UPGMA. Está rotulado "Árbol guía (UPGMA)" en la vista, pero el archivo exportado no lleva esa salvedad y es fácil confundirlo con una filogenia.
6. `analysis/search.rs:133`: en proteínas la búsqueda es texto exacto en una sola hebra y sin IUPAC. Es coherente, pero la interfaz no lo indica.
