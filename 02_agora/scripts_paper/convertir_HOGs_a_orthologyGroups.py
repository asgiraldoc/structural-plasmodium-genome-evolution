#!/usr/bin/env python3
"""
convertir_HOGs_a_orthologyGroups.py

Toma un archivo N<k>.tsv (Origen: Phylogenetic_Hierarchical_Orthogroups de OrthoFinder)
y lo convierte en orthologyGroups.N<k>.list, donde cada línea contiene
todos los IDs de genes (separados por espacios) que pertenecen a ese HOG.

Formato esperado de N<k>.tsv (tab-separado), por ejemplo:

OG  Gene  Tree Parent Clade  Pcoatneyi_genome  PcynM_genome  Pgonderi_genome  ...
OG0000000  n36  PvivaxMHC087_000131700  PVPAM_000036900  PVW1_060005000
OG0000000  n41  PVP01_0006570, PVP01_0736400  PVPAM_000044600
...

- La **primera línea** es Cabecera: comienza con "OG" y lista las especies (etiquetas).
- Cada línea posterior tiene:
    Col 0: ID de ortogrupo (ej. OG0000000)
    Col 1: número de nodo interno (ej. n36)
    Col 2: otro metadato (ej. nombre de gen en el ancestro, ignoramos)
    A partir de la **columna 3** en adelante, vienen los genes extantes por especie.
      Cada campo de especie puede contener uno o varios IDs separados por comas.

Este script:
  1. Salta la primera línea (cabecera).
  2. Para cada línea de dato:
     - Extrae, desde la columna 3 en adelante, todos los IDs de genes.
     - Divide cada campo por comas y espacios para obtener tokens de genes.
     - Junta todos los genes de todas las columnas de ese HOG en una sola lista.
     - Escribe esa lista como una línea en orthologyGroups.<Nodo>.list.

Uso:
    ./convertir_HOGs_a_orthologyGroups.py <N<k>.tsv> <NombreNodo> <DirectorioSalida>

Ejemplo:
    ./convertir_HOGs_a_orthologyGroups.py N5.tsv N5 orthologyGroups
"""

import sys
import os

def convertir(input_tsv, nombre_ancestro, out_dir="."):
    """
    Lee input_tsv y escribe orthologyGroups.<nombre_ancestro>.list en out_dir.
    """
    os.makedirs(out_dir, exist_ok=True)

    outfile = os.path.join(out_dir, f"orthologyGroups.{nombre_ancestro}.list")
    with open(input_tsv, 'r') as tsv, open(outfile, 'w') as out:
        line_count = 0
        for linea in tsv:
            linea = linea.strip()
            if not linea:
                continue

            if line_count == 0:
                line_count += 1
                continue
            line_count += 1

            cols = linea.split('\t')
            campos_especies = cols[3:]
            genes_todos = []

            for campo in campos_especies:
                campo = campo.strip()
                if not campo or campo.upper() == "NA":
                    continue
                tokens = [x.strip() for x in campo.replace(",", " ").split() if x.strip()]
                genes_todos.extend(tokens)

            if not genes_todos:
                continue

            out.write(" ".join(genes_todos) + "\n")

    print(f"[INFO] Creado archivo: {outfile}")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Uso: convertir_HOGs_a_orthologyGroups.py <N<k>.tsv> <NombreNodo> <DirectorioSalida>")
        print("Ejemplo: convertir_HOGs_a_orthologyGroups.py N5.tsv N5 orthologyGroups")
        sys.exit(1)

    input_tsv = sys.argv[1]
    nombre_anc = sys.argv[2]
    out_dir = sys.argv[3]
    convertir(input_tsv, nombre_anc, out_dir)
