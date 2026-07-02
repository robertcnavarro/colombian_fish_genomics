#!/usr/bin/env python3
# =============================================================================
# PROCESS_GENOMES.PY
# FUENTE DE DATOS: SiB Colombia (DwC-A) y NCBI Datasets (all_fish.json)
# PROPÓSITO: Auditoría bioinformática cruzada para determinar qué especies 
# dulceacuícolas de Colombia poseen ensamblajes genómicos públicos empíricos.
# =============================================================================

import json
import pandas as pd
from pathlib import Path

def process_json_results(json_file, csv_file="peces_colombia_completo.csv"):
    """Convierte JSON de datasets a DataFrame e identifica endémicas y nativas"""
    
    # Cargar lista oficial de peces de Colombia
    df_colombia = pd.read_csv(csv_file)
    endemicas = set(df_colombia[df_colombia['Estatus_Establecimiento'] == 'Endémica']['Nombre_Cientifico'].str.lower())
    nativas = set(df_colombia[df_colombia['Estatus_Establecimiento'] == 'Nativa']['Nombre_Cientifico'].str.lower())
    
    genomes = []
    
    with open(json_file, 'r') as f:
        for line in f:
            if not line.strip():
                continue
            try:
                data = json.loads(line)
                
                org = data.get("organism", {})
                org_name = org.get("organism_name", "")
                org_name_lower = org_name.lower()
                tax_id = org.get("tax_id", "")
                
                assembly_info = data.get("assembly_info", {})
                assembly_level = assembly_info.get("assembly_level", "unknown")
                accession = data.get("accession", "")
                assembly_name = assembly_info.get("assembly_name", "")
                
                # Métricas de calidad
                stats = data.get("assembly_stats", {})
                total_length = float(stats.get("total_sequence_length", 0))
                scaffold_n50 = float(stats.get("scaffold_n50", 0))
                scaffold_count = int(stats.get("number_of_scaffolds", stats.get("scaffold_count", 0)))
                contig_n50 = float(stats.get("contig_n50", 0))
                gc_percent = float(stats.get("gc_percent", 0))
                
                is_endemic = org_name_lower in endemicas
                is_native = org_name_lower in nativas
                is_colombian = is_endemic or is_native
                
                if is_colombian:
                    genomes.append({
                        "species": org_name,
                        "tax_id": tax_id,
                        "accession": accession,
                        "assembly_level": assembly_level,
                        "assembly_name": assembly_name,
                        "total_length_Mb": total_length / 1e6 if total_length else 0,
                        "scaffold_N50_Mb": scaffold_n50 / 1e6 if scaffold_n50 else 0,
                        "contig_N50_Mb": contig_n50 / 1e6 if contig_n50 else 0,
                        "scaffold_count": scaffold_count,
                        "gc_percent": gc_percent,
                        "is_endemic": is_endemic,
                        "is_native": is_native,
                        "is_colombian": is_colombian
                    })
                    tipo = "Endémica" if is_endemic else "Nativa"
                    print(f"✅ {org_name} ({tipo}) [{assembly_level}] - {accession}")
                    
            except json.JSONDecodeError:
                continue
    
    df = pd.DataFrame(genomes)
    return df, len(endemicas), len(nativas)

def main():
    print("=" * 70)
    print("PROCESANDO GENOMAS DE PECES COLOMBIANOS (CATÁLOGO COMPLETO)")
    print("=" * 70)
    
    # Procesar resultados sobre la base de todos los peces Actinopterygii extraídos
    df, total_endemicas_lista, total_nativas_lista = process_json_results("all_fish.json")
    
    if len(df) == 0:
        print("\n❌ No se encontraron resultados en all_fish.json. Verifica la descarga de NCBI.")
        return
    
    # Estadísticas
    print("\n" + "=" * 70)
    print("RESUMEN DE GENOMAS ENCONTRADOS")
    print("=" * 70)
    print(f"Total de genomas (Endémicas + Nativas): {len(df)}")
    print(f"  - Chromosome level: {len(df[df['assembly_level'] == 'Chromosome'])}")
    print(f"  - Scaffold level: {len(df[df['assembly_level'] == 'Scaffold'])}")
    print(f"  - Contig level: {len(df[df['assembly_level'] == 'Contig'])}")
    
    endemic_df = df[df['is_endemic'] == True].sort_values('species')
    native_df = df[df['is_native'] == True].sort_values('species')
    
    print(f"\n  - Especies endémicas con genoma: {len(endemic_df)} (de {total_endemicas_lista} en Colombia)")
    print(f"  - Especies nativas con genoma: {len(native_df)} (de {total_nativas_lista} en Colombia)")
    
    print("\n" + "=" * 70)
    print("ESPECIES ENDÉMICAS CON GENOMA DISPONIBLE")
    print("=" * 70)
    print(endemic_df[['species', 'assembly_level', 'accession', 'scaffold_N50_Mb']].to_string(index=False))
    
    # Guardar resultados
    df.to_csv("colombian_fish_genomes.csv", index=False)
    endemic_df.to_csv("endemic_fish_genomes.csv", index=False)
    
    print("\n" + "=" * 70)
    print("ARCHIVOS GUARDADOS:")
    print(f"  - colombian_fish_genomes.csv ({len(df)} registros totales)")
    print(f"  - endemic_fish_genomes.csv ({len(endemic_df)} registros endémicos)")
    print("=" * 70)
    
    # Generar reporte para manuscrito
    with open("reporte_genomas_manuscrito.md", "w") as f:
        f.write("# Colombian Freshwater Fish Genomes Survey\n\n")
        f.write(f"**Fecha de consulta:** {pd.Timestamp.now().strftime('%Y-%m-%d')}\n\n")
        f.write("## Resultados Globales\n\n")
        f.write(f"- Total de especies nativas e endémicas de peces en Colombia: {total_endemicas_lista + total_nativas_lista}\n")
        f.write(f"- Total de ensamblajes de NCBI encontrados para estas especies: {len(df)}\n")
        f.write(f"- Especies únicas endémicas con genoma: {len(endemic_df['species'].unique())} / {total_endemicas_lista}\n")
        f.write(f"- Especies únicas nativas con genoma: {len(native_df['species'].unique())} / {total_nativas_lista}\n")
        f.write(f"- **Cobertura genómica endémicas: {len(endemic_df['species'].unique())/total_endemicas_lista*100:.2f}%**\n\n")
        f.write("## Lista de genomas de endémicas\n\n")
        f.write(endemic_df[['species', 'assembly_level', 'accession', 'scaffold_N50_Mb']].to_markdown(index=False))
        f.write("\n\n## Lista de genomas nativas (muestra representativa)\n\n")
        f.write(native_df.head(10)[['species', 'assembly_level', 'accession', 'scaffold_N50_Mb']].to_markdown(index=False))
        f.write("\n")
    
    print("\n✅ Reporte para manuscrito actualizado: reporte_genomas_manuscrito.md")

if __name__ == "__main__":
    main()
