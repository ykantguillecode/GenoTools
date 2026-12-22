# Fase 18: búsqueda en línea (2026-12-22)

Registro de lo que se buscó y de lo que no se pudo obtener. Todo lo descargado está en `/tmp/claude-1000/s/376592143114/scratchpad/` (no es parte del repo).

## 1. Marcadores de peso molecular

**Bloqueado por bot-protection (HTTP 403, sin primaria obtenible):** neb.com (N3232, N3231, N3012, datacards `-/media/...`, `international.neb.com`, `neb-online.de`), thermofisher.com y `assets.thermofisher.com` salvo manuales concretos, bio-rad.com/en-us/sku, takarabio.com, fishersci.com. Promega devuelve 404 en las rutas probadas. Por tanto no hay hoja primaria NEB.

**Obtenido (fuente secundaria, datos factuales):** repositorio `mwdavis2/ApE`, `Accessory Files/DNA_ladders/` (HTTP 200 vía API de GitHub). Licencia: `LICENSE.md` propia, "not for redistribution... permission to use and copy for any purpose; modifications may not be re-distributed" y la API la marca NOASSERTION. Es software, no vale como licencia de datos; solo se usan los números (hechos, no se copia el fichero). Valores (los repetidos son bandas que co-migran, es decir, más intensas):
- NEB 1 kb (N3232): 10002 8001 6001 5001 4001 3001(x3, referencia) 2000 1500 1000 517 500. Rango NEB confirmado por buscador: 500-10 002 pb; 3,0 kb con intensidad aumentada (ficha de reventa en avantorsciences.com). `gel.rs` ya tiene 10 000...500 (10 bandas), coherente (NEB redondea a kb).
- NEB 100 bp (N3231): 1517 1200 1000(x3) 900 800 700 600 517(x3) 500(x3) 400 300 200 100. NEB: 12 bandas de 100 a 1517 pb, 500 y 1000 con intensidad aumentada (avantorsciences.com/pr/en/product/11630011). Las 12 bandas únicas: 1517, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100 (el 517 co-migra con el 500; no es una banda aparte en el gel).
- Lambda/HindIII: 23130 9416 6557 4361 2322 2027 564 125 pb. Fuente primaria: manual Thermo MAN0012986 (SM0101/SM0102), https://assets.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012986_Lambda_DNA_HindIII_Marker2_250ug_UG.pdf, HTTP 200, 211 369 B ("8 discrete fragments: 23130*, 9416, 6557, 4361*, 2322, 2027, 564, 125"; los * son extremos cohesivos cos que pueden dar una banda de 27 491 pb salvo calentar 5 min a 65 C y enfriar en hielo). Coinciden NEB N3012, Promega G1711 (según ApE), Ambion AM7720 y Labbox. Ya es `Ladder::LambdaHindIII`.
- Bio-Rad EZ Load 100 bp Molecular Ruler (1708352): 10 bandas, 100 a 1000 pb en pasos de 100 (resumen del buscador de la página de Bio-Rad; no se pudo abrir la hoja). 1 kb EZ Load (1708355): sin lista de bandas obtenida.

**Digestión in silico de J02459** (efetch NCBI, HTTP 200, 48 502 pb, dominio público): cortando A^AGCTT salen 6 sitios (tras las posiciones 23130, 25157, 27479, 36895, 37459, 44141) y 7 fragmentos: 23130, 9416, 6682, 4361, 2322, 2027, 564. NO salen las 8 bandas: 6682 = 6557 + 125, y el sitio que los separa no existe en J02459 (la lista de los fabricantes procede de otro mapa/secuencia de referencia). Conclusión: la lista de 8 bandas solo se justifica con la hoja de Thermo, no con J02459.

## 2. Importadores binarios

Formatos con muestra pública y especificación abierta:
- **Gene Construction Kit (.gck)**: `Tests/Gck/artificial.gck` (1565 B) de Biopython, licencia Biopython/BSD-3-Clause (`Bio/SeqIO/GckIO.py`, (c) Damien Goutte-Gattat, doble licencia). Especificación: https://incenp.org/dvlpt/docs/binary-sequence-formats/index.html (CC BY-SA 3.0; no se copia texto, se lee de referencia) y el parser de Biopython (BSD-3, compatible con GPL como referencia). Copiado a `muestras/binarios/gck/` (ignorado por git).
- **Xdna (DNA Strider / Serial Cloner, .xdna/.xprt)**: `Tests/Xdna/sample-a.xdna`, `sample-b.xdna`, `sample-c.xprt` (~1,3 kB), mismas licencia y especificación (`Bio/SeqIO/XdnaIO.py`). Copiado a `muestras/binarios/xdna/`.
- SnapGene .dna y ABI .ab1: ya los tiene el proyecto (Biopython `Tests/SnapGene/*.dna` y `Tests/Abi/*` también existen; spec inversa: https://merv1n34k.github.io/sgffp/format-spec.html).
- Biopython también trae muestras .sff (Roche), .nib; fuera del alcance.

Sin muestra pública ni especificación abierta (formatos propietarios): Clone Manager (.cm5), Vector NTI (.ma4 .pa4 .oa4 .ea4 .ca6), MacVector, Geneious (.geneious; docs de importación en manual.geneious.com sin estructura interna), Lasergene/DNASTAR, Sequencher, pDRAW32, CLC y Benchling (exportan GenBank/FASTA, sin binario propio). La búsqueda por extensión en GitHub solo devolvió ruido (`.cm5` son imágenes de CPC; `.geneiousWorkflow` son flujos, no secuencias) y se agotó el límite de la API. `.gcproj` aparece en `ZanzyTHEbar/Genetic-Projects`, sin licencia comprobada: no descargado. Estos formatos NO se implementan: sin muestras no se puede verificar.

## 3. Metilación y proveedores de enzimas

- **REBASE** (https://rebase.neb.com/rebase/rebase.files.html, HTTP 200; el certificado del servidor no verifica con las CA del sistema, se leyó con `curl -k` solo texto público): "Each month, a set of REBASE data files are distributed to the scientific community at no charge via a regular emailing list, and made available at our anonymous ftp site (ftp.neb.com)". Portada: "REBASE is an open database provided to benefit the scientific community. Adaptation or distribution of information from REBASE should also remain open and accessible to the public. If you include or otherwise utilize REBASE information... please cite: Roberts R.J., Vincze T., Posfai J., Macelis D., Nucleic Acids Res. 51: D629-D630 (2023), doi:10.1093/nar/gkac975". Cada fichero lleva la cabecera "Copyright (c) Dr. Richard J. Roberts, 2024. All rights reserved." No hay licencia explícita: la combinación "all rights reserved" + "debe seguir abierto" no es inequívocamente compatible con GPL. Recomendación: no incluir los ficheros en el repo sin permiso escrito (rebase@neb.com), o leerlos en tiempo de ejecución desde un fichero del usuario.
- Datos útiles: `link_withrefm` (v612, 4,4 MB, 6113 enzimas): campo 3 sitio de corte, campo 4 "METHYLATION SITE" (posición que metila la metilasa propia, p. ej. EcoRI `3(6)`; NO es la sensibilidad de la enzima a Dam/Dcm/CpG), campo 7 códigos de proveedor (EcoRI `BIJNQRSVXZ`). `link_emboss_s`: B Thermo Fisher, E Agilent, I SibEnzyme, J Nippon Gene, K Takara, M Roche, N NEB, O Toyobo, Q CHIMERx, R Promega, S Sigma, V Vivantis, X EURx, Z Enzynomics. Descargados en `.../scratchpad/rebase/` (no copiados al repo).
- **Sensibilidad a Dam/Dcm/CpG**: no obtenida. NEB (`/tools-and-resources/usage-guidelines/dam-dcm-and-cpg-methylation`) y Thermo (página de methylation sensitivity) devuelven 403. REBASE no distribuye la sensibilidad por enzima en estos ficheros. Queda como entrada del usuario (marcas editables ya existentes).

## Resumen

Usable ya: bandas de λ/HindIII (hoja Thermo primaria), 100 bp NEB de 12 bandas y 1 kb NEB (secundaria), EZ Load 100 bp (100-1000); muestras .gck y .xdna (BSD-3) con spec abierta. No usable: hojas NEB, sensibilidad a metilación, proveedores de REBASE (copyright reservado), binarios propietarios.
