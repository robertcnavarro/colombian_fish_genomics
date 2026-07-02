# Instrucciones para Reproducir la Validación PAML

## Requisitos previos

1. **PAML (Phylogenetic Analysis by Maximum Likelihood)**
   - Descargar de: http://abacus.gene.ucl.ac.uk/software/paml.html
   - O instalar con conda: `conda install -c bioconda paml`

2. **Python 3.8+** con las librerías: pandas, numpy

## Estructura de archivos necesaria

```text
data/paml_validation/
├── accession1_gene1.phy # Alineamiento PHYLIP
├── accession1_gene1.ctl # Archivo de control PAML
├── accession1_gene2.phy
├── accession1_gene2.ctl
└── ...

data/empirical_evolution_metrics.csv # Valores NG86
```

## Ejecutar la validación

```bash
python3 run_paml_validation_complete.py
```

### Outputs generados

- `output/paml_validation_results.csv` - Tabla completa de comparación
- `output/supplementary_paml_validation.md` - Material suplementario formateado

## Verificación manual (opcional)

Para un solo par de secuencias, ejecutar manualmente:
```bash
cd data/paml_validation
echo "((1, 2));" > dummy.trees # Archivo requerido por codeml (runmode = -2)
codeml accession1_gene1.ctl
cat accession1_gene1.mlc | grep "omega"
```

## Interpretación

- **ω (dN/dS) < 0.5** → Selección purificadora (conservación funcional)
- **0.5 ≤ ω < 1.0** → Selección neutral o casi-neutral
- **ω ≥ 1.0** → Selección positiva (adaptación)

## Nota para revisores

Todos los alineamientos y archivos de control están disponibles en `data/paml_validation/` para su revisión y reproducción independiente.
