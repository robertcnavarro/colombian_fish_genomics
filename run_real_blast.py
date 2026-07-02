# =============================================================================
# RUN_REAL_BLAST.PY
# FUENTE DE DATOS: Alineamientos empíricos locales vía NCBI BLAST+ v2.16.0
# PROPÓSITO: Construye bases de datos genómicas a partir de secuencias FASTA
# descargadas y evalúa empíricamente la presencia e identidad de genes diana.
# =============================================================================
import os
import glob
import subprocess
import pandas as pd
from pathlib import Path

# Configuración de herramientas (usando los binarios locales descargados)
BLASTN = "./ncbi-blast-2.16.0+/bin/blastn"
MAKEBLASTDB = "./ncbi-blast-2.16.0+/bin/makeblastdb"

# Archivos de entrada/salida
QUERY_FASTA = "data/ref_genes.fasta"
GENOMES_DIR = "data/genomes/"
OUTPUT_CSV = "data/real_blast_results.csv"

GENES_LIST = ["MHC-I", "MHC-II", "TLR3", "TLR7", "RIG-I", "MDA5", "IL-1b", "IL-10", "TNF-a", "IFN-g", "HSP70", "HSP90"]

def main():
    if not os.path.exists(QUERY_FASTA):
        print(f"❌ Error: Archivo de consultas {QUERY_FASTA} no encontrado.")
        return
        
    print("======================================================")
    print(" INICIANDO ALINEAMIENTO BLAST REAL PARA PECES ENDÉMICOS")
    print("======================================================")
    
    # Encontrar todos los FASTA descargados
    fasta_files = glob.glob(f"{GENOMES_DIR}**/*.fna", recursive=True)
    if not fasta_files:
        print("❌ No se encontraron archivos .fna en data/genomes/")
        return
        
    results = []
    
    for fna in fasta_files:
        genome_path = Path(fna)
        accession = genome_path.parent.name
        db_path = str(genome_path.with_suffix(''))
        
        print(f"\nProcesando genoma: {accession}")
        
        # 1. Crear Base de Datos BLAST
        if not os.path.exists(f"{db_path}.nhr"):
            print(f"  -> Construyendo base de datos BLAST local...")
            cmd_db = [MAKEBLASTDB, "-in", str(genome_path), "-dbtype", "nucl", "-out", db_path, "-parse_seqids"]
            subprocess.run(cmd_db, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        else:
            print("  -> Base de datos BLAST ya existe.")
            
        # 2. Ejecutar BLASTn
        blast_out = f"data/blast_{accession}.tsv"
        print(f"  -> Ejecutando blastn...")
        cmd_blast = [
            BLASTN, "-query", QUERY_FASTA, "-db", db_path, 
            "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore",
            "-out", blast_out, "-evalue", "1e-5", "-max_target_seqs", "1"
        ]
        subprocess.run(cmd_blast)
        
        # 3. Parsear resultados (Outfmt 6)
        hit_dict = {gene: 0.0 for gene in GENES_LIST} # 0% por defecto
        if os.path.exists(blast_out):
            try:
                df_blast = pd.read_csv(blast_out, sep='\t', header=None, 
                                       names=["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", 
                                              "qstart", "qend", "sstart", "send", "evalue", "bitscore"])
                for _, row in df_blast.iterrows():
                    gene = str(row['qseqid']).strip()
                    pident = float(row['pident'])
                    if gene in hit_dict:
                        # Si hay múltiples hits, guardamos el de mayor identidad
                        if pident > hit_dict[gene]:
                            hit_dict[gene] = pident
            except pd.errors.EmptyDataError:
                pass # Archivo vacío, no hubo hits
                
        # Guardamos el diccionario de este genoma
        row_data = {"accession": accession}
        row_data.update(hit_dict)
        results.append(row_data)
        
    # Guardar matriz final
    df_results = pd.DataFrame(results)
    df_results.to_csv(OUTPUT_CSV, index=False)
    print(f"\n✅ Análisis completado. Matriz de identidad guardada en: {OUTPUT_CSV}")

if __name__ == "__main__":
    main()
