#!/bin/bash
# Download every input used by the re-annotation pipeline.
# Usage: 00_download.sh <src_dir>
set -euo pipefail
SRC=$1
mkdir -p "$SRC"/{inrae,ncbi,genbank,ensembl,uniprot,pfam,interpro,panther,planttfdb}

# --- INRAE MtrunA17r5.0-ANR r1.9 (gene models, functional annotation, curated names, Mt4.0 correspondence)
I=https://medicago.toulouse.inra.fr/MtrunA17r5.0-ANR/downloads/1.9
( cd "$SRC/inrae"
  for f in 20220708_MtrunA17r5.0-ANR-EGN-r1.9_Annotation.zip 20220812_CorrespondanceTables.zip \
           Mt_gene_Acronyms_IDs_latest.xlsx MtrunA17r5.0-ANR-EGN-r1.9.release_notes.tsv; do
    curl -sS --retry 5 -O "$I/$f"; done
  D=20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation
  unzip -q -o 20220708_MtrunA17r5.0-ANR-EGN-r1.9_Annotation.zip "$D/fasta/*prot.fasta" "$D/README" "$D/sources/iTAK/*" \
        "$D/sources/PlantTFcat/*" "$D/sources/uniprot/*" "$D/sources/blast2go/*.tsv" "$D/sources/iprscan/*.tsv" \
        "$D/annotation/*.tsv" "$D/annotation/*.gff3"
  unzip -q -o 20220812_CorrespondanceTables.zip "20220812_CorrespondanceTables/JCVI-Mt4.0v2-gene.tsv" )

# --- NCBI RefSeq annotation GCF_003473485.1-RS_2025_04 and GenBank GCA_003473485.2 (r1.6, RHN proteins)
N=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/003/473/485/GCF_003473485.1_MtrunA17r5.0-ANR
P=GCF_003473485.1_MtrunA17r5.0-ANR
( cd "$SRC/ncbi"
  for f in ${P}_protein.faa.gz ${P}_genomic.gff.gz ${P}_feature_table.txt.gz ${P}_assembly_report.txt README_GCF_003473485.1-RS_2025_04; do
    curl -sS --retry 5 -O "$N/$f"; done )
G=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/003/473/485/GCA_003473485.2_MtrunA17r5.0-ANR
( cd "$SRC/genbank"
  for f in GCA_003473485.2_MtrunA17r5.0-ANR_protein.faa.gz GCA_003473485.2_MtrunA17r5.0-ANR_genomic.gff.gz \
           GCA_003473485.2_MtrunA17r5.0-ANR_feature_table.txt.gz; do curl -sS --retry 5 -O "$G/$f"; done )

# --- Ensembl Plants (stable IDs gene0..geneN)
E=https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current
( cd "$SRC/ensembl"
  curl -sS --retry 5 -O "$E/fasta/medicago_truncatula/pep/Medicago_truncatula.MtrunA17r5.0_ANR.pep.all.fa.gz" )

# --- UniProtKB/Swiss-Prot and Arabidopsis reference proteome
U=https://rest.uniprot.org/uniprotkb/stream
( cd "$SRC/uniprot"
  curl -sS --retry 5 -O https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz
  curl -sS --retry 5 -O https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/reldate.txt
  curl -sS --retry 5 -o sprot_info.tsv.gz "$U?query=reviewed:true&format=tsv&compressed=true&fields=accession,id,protein_name,gene_names,organism_name,organism_id,lineage_ids,protein_existence,annotation_score,length,cc_function,lit_pubmed_id,keyword"
  curl -sS --retry 5 -o ath_info.tsv.gz "$U?query=proteome:UP000006548&format=tsv&compressed=true&fields=accession,id,reviewed,protein_name,gene_names,gene_oln,length,annotation_score,protein_existence"
  curl -sS --retry 5 -o ath.fasta.gz "$U?query=proteome:UP000006548&format=fasta&compressed=true" )

# --- Pfam, InterPro, PANTHER
( cd "$SRC/pfam"; for f in Pfam-A.hmm.gz Pfam.version.gz; do curl -sS --retry 5 -O "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/$f"; done )
( cd "$SRC/interpro"; for f in entry.list ParentChildTreeFile.txt release_notes.txt; do curl -sS --retry 5 -O "https://ftp.ebi.ac.uk/pub/databases/interpro/current_release/$f"; done
  mkdir -p r87 && cd r87 && for f in entry.list ParentChildTreeFile.txt; do curl -sS --retry 5 -O "https://ftp.ebi.ac.uk/pub/databases/interpro/releases/87.0/$f"; done )
( cd "$SRC/panther"; curl -sS --retry 5 -O https://data.pantherdb.org/ftp/hmm_classifications/current_release/PANTHER19.0_HMM_classifications )

# --- PlantTFDB v5
( cd "$SRC/planttfdb"
  for f in download/TF_list/Mtr_TF_list.txt.gz download/TF_list/Ath_TF_list.txt.gz download/seq/PlantTFDB-all_TF_pep.fas.gz; do
    curl -sS --retry 5 -O "https://planttfdb.gao-lab.org/$f"; done )
