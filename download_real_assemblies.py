#!/usr/bin/env python3
# =============================================================================
# DOWNLOAD_REAL_ASSEMBLIES.PY
# FUENTE DE DATOS: NCBI Assembly Database (vía NCBI Datasets CLI)
# PROPÓSITO: Descarga secuencias genómicas completas (.fna) de especies 
# de peces dulceacuícolas colombianos identificados previamente.
# =============================================================================
import os
import subprocess
import pandas as pd
from pathlib import Path
import shutil

def download_assemblies():
    print("=========================================================")
    print(" INICIANDO DESCARGA EMPÍRICA DE GENOMAS REALES (FASTA)")
    print("=========================================================")
    
    csv_file = "colombian_fish_genomes.csv"
    if not os.path.exists(csv_file):
        print(f"❌ Error: {csv_file} no encontrado. Ejecuta Phase 3 primero.")
        return
        
    df = pd.read_csv(csv_file)
    accessions = df["accession"].dropna().unique().tolist()
    
    # También agregamos las 2 referencias explícitas
    accessions.extend(["GCF_001858045.2", "GCF_000951615.1"]) # Tilapia y Carpa
    
    genomes_dir = Path("data/genomes")
    genomes_dir.mkdir(parents=True, exist_ok=True)
    
    datasets_bin = "./datasets"
    if not os.path.exists(datasets_bin):
        print("❌ Error: binario 'datasets' de NCBI no encontrado en el directorio actual.")
        return
        
    print(f"Se encontraron {len(accessions)} accessions únicos para descargar.")
    
    for i, acc in enumerate(accessions, 1):
        target_dir = genomes_dir / acc
        if target_dir.exists() and any(target_dir.glob("*.fna")):
            print(f"[{i}/{len(accessions)}] ⏭️  {acc} ya descargado. Omitiendo.")
            continue
            
        print(f"[{i}/{len(accessions)}] ⬇️  Descargando {acc}...")
        zip_path = genomes_dir / f"{acc}.zip"
        
        # Ejecutar descarga con NCBI datasets
        cmd = [
            datasets_bin, "download", "genome", "accession", acc,
            "--include", "genome", "--filename", str(zip_path)
        ]
        
        result = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        if result.returncode == 0 and zip_path.exists():
            # Descomprimir
            print(f"    📦 Descomprimiendo {acc}...")
            subprocess.run(["unzip", "-q", "-o", str(zip_path), "-d", str(target_dir)])
            zip_path.unlink() # Borrar zip
            
            # Mover el archivo .fna a la raíz del target_dir para facilitar lectura de run_real_blast.py
            fna_files = list(target_dir.glob("**/*.fna"))
            for fna in fna_files:
                dest = target_dir / fna.name
                if fna != dest:
                    shutil.move(str(fna), str(dest))
            
            print(f"    ✅ {acc} completado exitosamente.")
        else:
            print(f"    ❌ Error al descargar {acc}: {result.stderr}")
            
    print("\n✅ ¡TODOS LOS ENSAMBLAJES HAN SIDO DESCARGADOS!")
    print("Ahora puedes ejecutar 'python3 run_real_blast.py' para analizar las secuencias físicas en vivo.")

if __name__ == "__main__":
    download_assemblies()
