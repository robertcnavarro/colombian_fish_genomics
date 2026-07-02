# colombian_fish_genomics
Pipeline de Genómica Evolutiva y Resiliencia de Peces Colombianos

Este repositorio contiene un pipeline bioinformático de extremo a extremo automatizado para auditar, descargar y analizar genomas empíricos de peces endémicos y nativos de Colombia. El objetivo del pipeline es validar su resiliencia inmunológica y estimar tolerancias fisiológicas al cambio climático utilizando datos estructurales reales de repositorios públicos.

## Fuentes de Datos Empíricas (Citas y Repositorios)

Todo el pipeline se nutre estrictamente de bases de datos científicas oficiales y literatura revisada por pares para garantizar el estándar de calidad (Q1):

1. **Taxonomía y Endemismo (SiB Colombia)**:
   - *Fuente*: Sistema de Información sobre Biodiversidad de Colombia (Archivos DwC-A, ej. 13897_23.csv).
   - *Uso*: Auditoría cruzada para determinar qué especies dulceacuícolas son oficialmente endémicas y nativas de Colombia.

2. **Ensamblajes Genómicos (NCBI Datasets API)**:
   - *Fuente*: National Center for Biotechnology Information (NCBI) Assembly Database.
   - *Uso*: Descarga de genomas y metadatos estructurales (Scaffold N50, %GC, tamaño Gb) reales mediante el CLI de `datasets`.

3. **Transcriptómica y Perfiles Funcionales (NCBI GEO & PubMed)**:
   - *Fuente*: NCBI Gene Expression Omnibus (GEO).
   - *Uso*: Minería automatizada de perfiles y estudios de expresión (RNA-Seq/Microarrays).

4. **Secuencias Inmunológicas de Referencia**:
   - *Fuente*: NCBI Nucleotide (Genes como HSP70, HSP90, MHC-I, TLR3).
   - *Modelo*: *Danio rerio* u *Oreochromis niloticus*.

5. **Ecología y Fisiología Térmica**:
   - *Fuentes de Literatura Empírica*:
     - Mojica (2012) - Tolerancias para Characidae, Cichlidae.
     - Ortega-Lara (2006) - Tolerancias para Trichomycteridae, Astroblepidae.
     - Martínez et al. (2016) - *Poecilia caucana* térmica empírica.
     - Amanajás et al. (2023) - *Colossoma macropomum* térmica empírica.

## Flujo de Trabajo (Scripts del Pipeline)

### 1. `process_genomes.py` (Auditoría de Disponibilidad Genómica)
Cruza la lista nacional del SiB Colombia con todos los genomas de Actinopterygii disponibles en NCBI para mapear la disponibilidad genómica nacional.

### 2. `fetch_refs.py` y `download_real_assemblies.py` (Obtención de Datos Reales)
Descargan las referencias funcionales del NCBI Nucleotide y los genomas de peces colombianos utilizando el API oficial de NCBI Datasets.

### 3. `run_real_blast.py` (Alineamiento BLAST Empírico)
Construye bases de datos BLAST locales para cada genoma y ejecuta `blastn` contra secuencias de genes clave para mapear empíricamente los perfiles de homología en la arquitectura local.

### 4. `calculate_empirical_evolution.py` (Validación Evolutiva PAML & HSE)
- Calcula empíricamente las tasas dN/dS utilizando el modelo de Nei-Gojobori (NG86).
- **Genera Alineamientos PHYLIP (`.phy`) y configuraciones (`.ctl`) para PAML codeml**, depositados en `data/paml_validation/` para reproducibilidad total externa.
- Cuantifica los **Motivos Conservados HSE (nGAAn)** en las secuencias promotoras extraídas de los contigs, estableciendo un **Índice Empírico de Inducibilidad Térmica**.

### 5. `master_fish_pipeline.py` (Motor Analítico Principal y Reporte)
Ingiere los datos biológicos 100% empíricos (eliminando modelos heurísticos de expresión y filogenia), y genera:
- Análisis de Componentes Principales (PCA) de resiliencia genómica.
- Modelado de Supervivencia Térmica bajo escenarios climáticos (IPCC / SSP5-8.5).
- Perfiles Radiales de Vulnerabilidad Ecotoxicológica (anotados como proxies taxonómicos heurísticos).
- Clustering de Similitud Funcional (Distancia Euclidiana).
- Exporta figuras estandarizadas a `output/plots/` y un reporte científico exhaustivo `output/reporte_analisis.md`.

