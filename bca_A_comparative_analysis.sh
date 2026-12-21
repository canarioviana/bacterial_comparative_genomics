# Bash script for comparative analysis of bacterial genomes
#
# ⚠️ DO NOT execute this script entirely at once!
# Copy and paste individual command lines into the Linux terminal as needed.
# This file uses the .sh extension only to enable Bash syntax highlighting in text editors.
#
# Author: Marcus Vinicius Canário Viana
# Repository: https://github.com/canarioviana/bacterial_comparative_genomics
#

############################################################
## SUMMARY
############################################################

############################################################
## 1) Input genomes 
############################################################

############################################################
## 1.1) Input genomes from NCBI GenBank

# Input file list
# Create the file 1_assembly_ids.tsv contaning accession numbers and strains names separated by tab, one per line and no column names

# Send the file to the directory "comparative_analysis"
# Remove Windows line brakes from the file
sed -i 's/\r//' 1_assembly_ids.tsv

############################################################
## 1.2) Assembly files directory

# Create the genomes directory
mkdir -p 1_genomes

# Activate Conda environment
conda activate datasets
# Download compressed dehydrated directory
datasets download genome accession \
--assembly-version latest \
--include genome \
--dehydrated \
--inputfile 1_assembly_ids.tsv \
--filename genome_data.zip
# Unzip genome_data.zip
unzip genome_data.zip
# Rehydrate directory
datasets rehydrate --directory .
# Move assembly files to 1_genomes
mv ncbi_dataset/data/*/*.fna 1_genomes
# Remove sufix from file names and change file extension
cd 1_genomes
rename 's/(.*?_.*?)_.*/$1.fasta/' *.fna
cd ..
# Delete temporary files and directory
rm -r genome_data.zip ncbi_dataset README.md md5sum.txt
# Rename files according to the file 1_assembly_ids.tsv
parallel --colsep "\t" -a 1_assembly_ids.tsv mv 1_genomes/{1}.fasta 1_genomes/{2}.fasta

############################################################
## 1.3) Private input genomes

# Put the private genome assembly files in fasta format the directory 1_genomes
# The files should have the extension .fna and no special charactes in the name


############################################################
## 2) Taxonomy and assembly quality control
############################################################

############################################################
## 2.1) GTDB-Tk
# Requires ~150GB of RAM if the species is not identified by the ANI screening step (v2.72 and database r232)
# In case you this happens and you do not have enough RAM add manually these parameters
# to the GTDB-Tk command line:
# "--scratch_dir /tmp/gtdbtk_scratch_${USER}_$$"
# "--pplacer_cpus" followed by a number of CPUs (>= 4)

# Create scratch directory
scratch_dir="/tmp/gtdbtk_scratch_${USER}_$$"
mkdir -p "$scratch_dir"

# Activate conda environment
conda activate gtdbtk
# Threads available (leave one free for the system)
ncpu=$(nproc --ignore=1)
# pplacer memory grows with its thread count: use half of the
# available threads, at least 1 and at most 12
pplacer_cpus=$(( ncpu / 2 ))
(( pplacer_cpus < 1 ))  && pplacer_cpus=1
(( pplacer_cpus > 12 )) && pplacer_cpus=12
# Run software
gtdbtk classify_wf \
    --cpus "$ncpu" \
    --pplacer_cpus "$pplacer_cpus" \
    --scratch_dir "$scratch_dir" \
    --genome_dir 1_genomes \
    --extension fasta \
    --out_dir "2_gtdbtk"
# Deactivate Conda environment
conda deactivate

# Delete the temporary data
rm -rf "$scratch_dir"

# Copy and rename output files
for type in "bac120:bacteria" "ar53:archaea"; do
    src="2_gtdbtk/gtdbtk.${type%:*}.summary.tsv"
    label="${type#*:}"
    
    if [ -f "$src" ]; then
        cp "$src" "2_gtdbtk/gtdbtk_${label}.tsv"
        cp "2_gtdbtk/gtdbtk_${label}.tsv" "2_gtdbtk_${label}.tsv"
    fi
done
# Concatenate archeae and bacteria files
if [ -f 2_gtdbtk/gtdbtk_archaea.tsv ] && [ -f 2_gtdbtk/gtdbtk_bacteria.tsv ]; then
    awk 'NR==1 || FNR>1' \
    2_gtdbtk/gtdbtk_archaea.tsv 2_gtdbtk/gtdbtk_bacteria.tsv \
    > 2_gtdbtk/gtdbtk_arquea_bacteria.tsv
    cp 2_gtdbtk/gtdbtk_arquea_bacteria.tsv 2_gtdbtk_arquea_bacteria.tsv
fi
# Delete intermediary files
rm -r 2_gtdbtk/classify 2_gtdbtk/*summary.tsv
# Compress the output directory
zip -r 2_gtdbtk.zip 2_gtdbtk 2_gtdbtk_*.tsv
# Delete the output directory
rm -r 2_gtdbtk


############################################################
## 2.2) TYGS
# https://tygs.dsmz.de/user_requests/new
# Send the files from 1_genomes


############################################################
## 2.3) CheckM2
# Activate Conda environment
conda activate checkm2
# Run the program
checkm2 predict \
--threads $(nproc --ignore=1) \
-x fasta \
--input 1_genomes \
--output-directory 2_checkm
# Deactivate Conda environment
conda deactivate
# Copy and rename the output file
cp 2_checkm/quality_report.tsv 2_checkm2.tsv
# Delete intermediary files
rm -r 2_checkm/diamond_output 2_checkm/protein_files
# Compress the output directory
zip -r 2_checkm.zip 2_checkm 2_checkm2.tsv
# Delete the output directory
rm -r 2_checkm

############################################################
## 2.4) GUNC
# Create an output directory
mkdir -p 2_gunc 2_gunc_temp
# Activate Conda environment
conda activate gunc
# Run the program
gunc run \
--threads $(nproc --ignore=1) \
--contig_taxonomy_output \
--file_suffix .fasta \
--input_dir 1_genomes \
--temp_dir 2_gunc_temp \
--out_dir 2_gunc
# Copy and rename the output file
cp 2_gunc/*maxCSS_level.tsv 2_gunc.tsv
# Plotting the data
# Create an output directory
mkdir -p 2_gunc/plot
# Loop through a list of files
for file in 2_gunc/diamond_output/*.out; do\
   gunc plot \
   --contig_display_num 0\
   --diamond_file $file \
   --out_dir 2_gunc/plot;\
done
# Deactivate Conda environment
conda deactivate
# Compress the output directory
zip -r 2_gunc.zip 2_gunc 2_gunc.tsv
# Delete the output directory
rm -r 2_gunc 2_gunc_temp 


############################################################
## 2.5) QUAST

# Activate Conda environment
conda activate quast
# Run the program
quast.py -m 0 -o 2_quast 1_genomes/*.fasta
# Deactivate Conda environment
conda deactivate
cp 2_quast/transposed_report.tsv 2_quast.tsv
# Compress the output directory
zip -r 2_quast.zip 2_quast 2_quast.tsv
# Delete the output directory
rm -r 2_quast


############################################################
## 3) Directory of selected genomes
############################################################

############################################################
## 3.1) Create list of genomes for downwstream analysis

# Copy the file 1_assembly_ids.tsv to 3_selected_genomes.tsv
cp 1_assembly_ids.tsv 3_selected_genomes.tsv
# Open the file in a text editor (nano)
nano 3_selected_genomes.tsv
# Delete the line of any genome that failed the quality control filters
# Save the file and exit
# Press CTRL + O to save the file. Confirm with Enter.
# Press CTRL + X to exit nano.

############################################################
## 3.2) Create a directory for the selected genomes

# Create the directory
mkdir -p 3_selected_genomes
# Copy the selected files
parallel --colsep "\t" -a 3_selected_genomes.tsv cp 1_genomes/{2}.fasta 3_selected_genomes/
# Compress the directory 3_selected_genomes
zip -r 3_selected_genomes.zip 3_selected_genomes
# Compress the directory 1_genomes
zip -r 1_genomes.zip 1_genomes
# Delete the directory 1_genomes
rm -r 1_genomes

############################################################
## 4) Genome annotation (Prokka OR PGAP)
############################################################

# ############################################################
# ## 4.1A) Prokka
# # Local annotation.

# # Create directory for genome annotation
# mkdir 4_genome_annotation

# # Activate Conda environment
# conda activate prokka
# # Loop through a list of files
# for file in 3_selected_genomes/*.fasta; do
#     #Extract file name
#     filename=${file##*/}
#     #Extract sample name
#     sample=${filename%%.*}
#     prokka \
#     --cpus $(nproc --ignore=1) \
#     --addgenes \
#     --centre "" \
#     --outdir 4_genome_annotation/${sample} \
#     --prefix ${sample} \
#     $file
# done
# # Deactivate Conda environment
# conda deactivate

# # Generate Prokka annotation summary files
# echo -e "Sample\tGene\tCDS\trRNA\ttRNA\ttmRNA" > 4_genome_annotation.tsv
# find 11_genome_annotation -type f -name "*.txt" | while read -r file; do
#     # Extract file name
#     filename=${file##*/}
#     # Extract sample name
#     sample=${filename%%.*}
#     # Convert lines to tab separated table lines
#     cds=$(grep -i "^CDS:" "$file" | cut -d':' -f2 | tr -d ' ')
#     gene=$(grep -i "^gene:" "$file" | cut -d':' -f2 | tr -d ' ')
#     rrna=$(grep -i "^rRNA:" "$file" | cut -d':' -f2 | tr -d ' ')
#     trna=$(grep -i "^tRNA:" "$file" | cut -d':' -f2 | tr -d ' ')
#     tmrna=$(grep -i "^tmRNA:" "$file" | cut -d':' -f2 | tr -d ' ')
#     # Add line to the output file
#     echo -e "${sample}\t${gene}\t${cds}\t${rrna}\t${trna}\t${tmrna}" >> 11_genome_annotation.tsv
# done

# # If you already had a genome annotated using Prokka, put the annotation directory inside 4_genome_annotation
# # The annotation directory must have the same prefix as the annotation files. For example: 4_genome_annotation/samplename/samplename.fna  

# # Compress the output directory
# zip -r 4_genome_annotation.zip 4_genome_annotation


############################################################
## 4.1B) PGAP (In case you do not want to use Prokka)
# Anotation already available from NCBI Refseq database
# NCBI selects the best genome assemblies from GenBank for the RefSeq database, so it has fewer genomes

# Create directory for genome annotation
mkdir -p 4_genome_annotation

# Activate Conda environment
conda activate datasets
# Download compressed and dehydrated directory
datasets download genome accession \
--assembly-version latest \
--include genome,protein,cds,gbff,gff3 \
--dehydrated \
--inputfile 3_selected_genomes.tsv \
--filename genome_data.zip
# Unzip genome_data.zip
unzip genome_data.zip
# Rehydrate directory
datasets rehydrate --directory .

# Organize output
while IFS=$'\t' read -r accession name others; do

    # Create output directory
    mkdir -p "4_genome_annotation/$name"

    # Input directory
    input_dir="ncbi_dataset/data/$accession"

    # Move files if they exist
    [[ -f "$input_dir/protein.faa" ]] &&
        mv "$input_dir/protein.faa" "4_genome_annotation/$name/$name.faa"

    [[ -f "$input_dir/cds_from_genomic.fna" ]] &&
        mv "$input_dir/cds_from_genomic.fna" "4_genome_annotation/$name/$name.ffn"

    [[ -f "$input_dir/genomic.gbff" ]] &&
        mv "$input_dir/genomic.gbff" "4_genome_annotation/$name/$name.gbk"

    [[ -f "$input_dir/genomic.gff" ]] &&
        mv "$input_dir/genomic.gff" "4_genome_annotation/$name/$name.gff"

    # Genomic FASTA
    mv "$input_dir/${accession}"_*_genomic.fna \
       "4_genome_annotation/$name/$name.fna"

done < <(tr -d '\r' < 3_selected_genomes.tsv | awk '1')

# Delete temporary files and directory
rm -r genome_data.zip ncbi_dataset README.md md5sum.txt

# If you already had a genome annotated using PGAP, put the annotation directory inside 4_genome_annotation
# The annotation directory must have the same prefix as the annotation files. For example: 4_genome_annotation/samplename/samplename.fna  

# Summarize annotation statistics from GBK structured comments into a TSV
# Args: $1 = input dir (default 4_genome_annotation), $2 = output TSV
summarize_genome_annotation() {
  local in_dir="${1:-4_genome_annotation}"
  local out_tsv="${2:-4_genome_annotation.tsv}"
  local -a cols=(
    "Annotation Name" "Annotation Software revision"
    "Genes (total)" "CDSs (total)" "Genes (coding)" "CDSs (with protein)"
    "Genes (RNA)" "rRNAs" "complete rRNAs" "tRNAs" "ncRNAs"
    "Pseudo Genes (total)" "CDSs (without protein)"
    "Pseudo Genes (ambiguous residues)" "Pseudo Genes (frameshifted)"
    "Pseudo Genes (incomplete)" "Pseudo Genes (internal stop)"
    "Pseudo Genes (multiple problems)"
  )
  local d s gbk key val row col

  [[ -d "$in_dir" ]] || { echo "[ERROR] Input directory not found: $in_dir" >&2; return 1; }

  { printf 'Sample'; printf '\t%s' "${cols[@]}"; printf '\n'; } > "$out_tsv"

  for d in "$in_dir"/*/; do
    s="$(basename "$d")"
    gbk="${d%/}/${s}.gbk"
    [[ -s "$gbk" ]] || { echo "[WARN] Missing or empty: $gbk" >&2; continue; }

    # Parse only the first annotation block (repeated per contig in multi-record GBKs)
    local -A kv=()
    while IFS=$'\t' read -r key val; do kv["$key"]="$val"; done < <(
      awk '
        /##Genome-Annotation-Data-START##/ { inblk = 1; next }
        /##Genome-Annotation-Data-END##/   { if (inblk) exit }
        inblk && index($0, "::") {
          i = index($0, "::")
          k = substr($0, 1, i - 1); v = substr($0, i + 2)
          gsub(/^[ \t]+|[ \t]+$/, "", k); gsub(/^[ \t]+|[ \t]+$/, "", v)
          if (v ~ /^[0-9,]+$/) gsub(/,/, "", v)   # 2,213 -> 2213
          print k "\t" v
        }' "$gbk"
    )

    row="$s"
    for col in "${cols[@]}"; do row+=$'\t'"${kv[$col]:-NA}"; done
    printf '%s\n' "$row" >> "$out_tsv"
    unset kv
  done

  echo "[INFO] Annotation summary written to $out_tsv"
}
summarize_genome_annotation "4_genome_annotation" "4_genome_annotation.tsv"

# Compress the output directory
zip -r 4_genome_annotation.zip 4_genome_annotation 4_genome_annotation.tsv


############################################################
## 5) Functional annotation and mobilome analysis
############################################################

############################################################
## 5.1) AMRFinderPlus

# Create an output directory
mkdir -p 5_amrfinder

# Declare annotation format
# annotation_format=prokka
annotation_format=pgap

# Activate Conda environment
conda activate amrfinder
# Loop through a list of sample files
for file in 4_genome_annotation/*/*.faa; do
    # Extract sample name
    # Extract file name
    filename=${file##*/}
    # Extract sample name
    sample=${filename%%.faa}
    
    # Inform current sample
    echo "AMRFinderPlus is processing sample: ${sample}"

    # Method 1 - Run AMRFinderPlus using nucleotide and proteins sequences
    # Run main software
    amrfinder \
    --threads $(nproc --ignore=1) \
    --database /db/amrfinder/latest \
    --plus \
    --annotation_format $annotation_format \
    --nucleotide "4_genome_annotation/${sample}/${sample}.fna" \
    --protein "4_genome_annotation/${sample}/${sample}.faa"  \
    --gff "4_genome_annotation/${sample}/${sample}.gff" \
    --name "${sample}" \
    --nucleotide_output "5_amrfinder/${sample}_amrfinder.fasta"\
    --protein_output "5_amrfinder/${sample}_amrfinder.faa"\
    --output "5_amrfinder/${sample}_amrfinder.tsv"

    # # Method 2 - Run AMRFinderPlus using only proteins sequences
    # # Run main software
    # amrfinder \
    # --threads $(nproc --ignore=1) \
    # --database /db/amrfinder/latest \
    # --plus \
    # --protein "${file}"  \
    # --name "${sample}" \
    # --protein_output "5_amrfinder/${sample}_amrfinder.faa"\
    # --output "5_amrfinder/${sample}_amrfinder.tsv"
done
# Deactivate Conda environment
conda deactivate

# Concatenate results
out=5_amrfinder.tsv
: > "$out"
for f in 5_amrfinder/*.tsv; do
    if [ ! -s "$out" ]; then
        head -n 1 "$f" > "$out"
    fi
    tail -n +2 "$f" >> "$out"
done

# Generate annotated matrix
python3 amrfinder_to_matrix.py 5_amrfinder/*.tsv

# Compress and delete the output directory
zip -r 5_amrfinder.zip 5_amrfinder 5_amrfinder*.tsv && rm -r 5_amrfinder

############################################################
## 5.2) RGI (CARD)

# Create the output directory
mkdir -p 5_rgi

# Activate Conda environment
conda activate rgi
# Loop through a list of sample files
for file in 4_genome_annotation/*/*.faa; do
    # Skip Bakta's hypothetical-only proteome, if present
    [[ "$file" == *.hypotheticals.faa ]] && continue
    # Extract file name
    filename=${file##*/}
    # Extract sample name
    sample=${filename%%.faa}

    # Inform current sample
    echo "RGI is processing sample: ${sample}"

    # Run main software
    rgi main \
        -n $(nproc --ignore=1) \
        --clean \
        -t protein \
        -i "${file}" \
        -o "5_rgi/${sample}"
done
# Deactivate Conda environment
conda deactivate

# Concatenate results
# RGI already writes the sample name as the first column, so only the
# header of that column is renamed
out=5_rgi.tsv
: > "$out"
for f in 5_rgi/*.txt; do
    if [ ! -s "$out" ]; then
        head -n 1 "$f" | awk 'BEGIN{FS=OFS="\t"}{$1="Name"; print}' > "$out"
    fi
    tail -n +2 "$f" >> "$out"
done

# Generate annotated matrix
python3 rgi_to_matrix.py  5_rgi/*.txt

# Compress and delete the output directory
zip -r 5_rgi.zip 5_rgi 5_rgi*.tsv && rm -r 5_rgi

############################################################
## 5.3) VFanalyzer (Virulence gene prediction)
# http://www.mgc.ac.cn/VFs/

############################################################
## 5.4) EggNOG-mapper (Gene functional annotation)

# Create the output directory
mkdir -p 5_eggnog_mapper

# Activate Conda environment
conda activate eggnog-mapper
# Loop through a list of files
for file in 4_genome_annotation/*/*.faa; do
    prefix=$(basename ${file} .faa)
    # Run EggNOG-mapper
    emapper.py --cpu $(nproc --ignore=1) -i $file --output "${prefix}" --output_dir 5_eggnog_mapper
    # Create an annotation table without comments
    grep -v '^##' 5_eggnog_mapper/"${prefix}".emapper.annotations > 5_eggnog_mapper/"${prefix}".emapper.annotations.tsv
done
# Deactivate Conda environment
conda deactivate

# Compress the output directory
zip -r 5_eggnog_mapper.zip 5_eggnog_mapper
# Delete the output directory
rm -r 5_eggnog_mapper emappertmp*

############################################################
## 5.5) COGclassifier (Gene functional annotation)

# Create an output directory
mkdir 5_cogclassifier

# Activate Conda environment
conda activate cogclassifier
# Loop through a list of files
for file in 4_genome_annotation/*/*.faa; do
    prefix=$(basename ${file} .faa)
    # Run COG classifier
    COGclassifier -t $(nproc --ignore=1) -i $file -o 5_cogclassifier/"${prefix}"
done
# Deactivate Conda environment
conda deactivate

# Compress the output directory
zip -r 5_cogclassifier.zip 5_cogclassifier
# Delete the output directory
rm -r 5_cogclassifier

############################################################
## 5.6) Blastkoala (Gene functional annotation)

# https://www.kegg.jp/blastkoala/

############################################################
## 5.7) dbCAN 

# Create an output directory
mkdir -p 5_dbcan

# Activate Conda environment
conda activate dbcan
# Loop through a list of sample files
for file in 4_genome_annotation/*/*.faa; do
    # Extract sample name
    # Extract file name
    filename=${file##*/}
    # Extract sample name
    sample=${filename%%.faa}

    # Create output directory
    mkdir -p "5_dbcan/${sample}_dbcan"

    # Run main software
    run_dbcan CAZyme_annotation \
    --threads $(nproc --ignore=1) \
    --db_dir /db/dbcan \
    --mode protein \
    --input_raw_data $file \
    --output_dir "5_dbcan/${sample}_dbcan"

    # Rename output files
    for outputfile in 5_dbcan/${sample}_dbcan/*; do
            outputfilename=${outputfile##*/}
        mv ${outputfile} "5_dbcan/${sample}_dbcan/${sample}_${outputfilename}"
    done
done
# Deactivate Conda environment
conda deactivate

# Compress directory
echo "Compressing output directory"
tar -c --use-compress-program=pigz -f 5_dbcan.tar.gz 5_dbcan
# Create checksum file
md5sum 5_dbcan.tar.gz > 5_dbcan.tar.gz.md5
# Delete the output directory
rm -r 5_dbcan

############################################################
## 5.8) MOB-suite

# Create an output directory
mkdir -p 5_mobsuite

# Activate Conda environment
conda activate mob_suite
# Loop through a list of files
for file in 4_genome_annotation/*/*.fna; do
    # Extract sample name (PGAP annotation)
    sample=$(basename "$file" .fna)
    # Run the program (sample_id avoids "36F.fna:" prefixes in the reports)
    mob_recon -n $(nproc --ignore=1) \
    --sample_id "$sample" \
    --infile "$file" \
    --outdir 5_mobsuite/${sample}_mobsuite
done
# Deactivate Conda environment
conda deactivate

# Merge report files keeping a single header line
# Args: $1 = report file name inside each sample dir, $2 = merged output file
merge_reports() {
    if find 5_mobsuite/ -maxdepth 2 -type f -name "$1" | grep -q .; then
        awk 'FNR == 1 && NR != 1 { next } NF' 5_mobsuite/*/"$1" > "$2"
    fi
}
# Merge contig_report.txt files
merge_reports contig_report.txt     5_mobsuite/5_mobsuite_contig_report_all.tsv
# Merge mobtyper_results.txt files
merge_reports mobtyper_results.txt  5_mobsuite/5_mobsuite_mobtyper_results_all.tsv
# Merge mge.report.txt files
merge_reports mge.report.txt        5_mobsuite/5_mobsuite_mge.report_all.tsv

# Copy merged mobtyper result file to main directory
if [[ -s 5_mobsuite/5_mobsuite_mobtyper_results_all.tsv ]]; then
    cp 5_mobsuite/5_mobsuite_mobtyper_results_all.tsv .
fi

# Rename MOB-suite fasta files
# Loop through a list of directories
for dir in 5_mobsuite/*/; do
    # Extract directory name
    dirname=${dir#*/}
    # Extract sample name
    sample=${dirname%%_mobsuite*}
    # Add sample name to the chromosome file name
    mv ${dir}chromosome.fasta ${dir}"$sample"_chromosome.fasta
    # Add sample name to the plasmid file name
    rename s/plasmid_/"$sample"_plasmid_/ ${dir}plasmid*
done

# Compress the output directory
zip -r 5_mobsuite.zip 5_mobsuite

# A plasmid classified on the primary cluster AF922 is the chromosome 2.

############################################################
## 5.9) ISEScan (Insertion sequence prediction)
# https://github.com/xiezhq/ISEScan

# Create the output directory
mkdir -p 5_isescan

# Activate Conda environment
conda activate isescan
# Loop through a list of files
for file in 4_genome_annotation/*/*.fna; do
    prefix=$(basename ${file} .fna)
    # Run ISEScan
    isescan.py --seqfile ${file} --output 5_isescan/"${prefix}" --nthread $(nproc --ignore=1)
done
# Deactivate Conda environment
conda deactivate

# Merge all per-genome tables into one, adding a genome column
first=1
for tsv in $(find 5_isescan -name "*.fna.tsv" | sort); do
    prefix=$(basename ${tsv} .fna.tsv)
    if [ ${first} -eq 1 ]; then
        # Write the header only once
        head -n 1 ${tsv} | sed 's/^/genome\t/' > 5_isescan_results.tsv
        first=0
    fi
    # Append data rows with the genome name
    tail -n +2 ${tsv} | sed "s/^/${prefix}\t/" >> 5_isescan_results.tsv
done

# Genome-level totals (one row per genome)
printf "genome\tnIS\tbps4IS\tdnaLen\tpctGenome\n" > 5_isescan_totals.tsv
# Per-family counts (long format, summed across contigs)
printf "genome\tfamily\tnIS\tbps4IS\n" > 5_isescan_families.tsv

for sum in $(find 5_isescan -name "*.fna.sum" | sort); do
    prefix=$(basename ${sum} .fna.sum)
    # Totals: take the 'total' row and recompute the percentage
    awk -v g="${prefix}" '$2=="total" {printf "%s\t%s\t%s\t%s\t%.2f\n", g, $3, $5, $6, 100*$5/$6}' \
        ${sum} >> 5_isescan_totals.tsv
    # Families: skip header and 'total', sum rows across contigs
    awk -v g="${prefix}" '$0 !~ /^#/ && NF>=6 && $2!="total" {n[$2]+=$3; b[$2]+=$5} \
        END {for (f in n) print g"\t"f"\t"n[f]"\t"b[f]}' ${sum} | sort >> 5_isescan_families.tsv
done

# Report genomes with no IS detected (no .sum produced)
for file in 4_genome_annotation/*/*.fna; do
    prefix=$(basename ${file} .fna)
    # Compare the first field exactly, without relying on a literal tab
    if ! awk -v p="${prefix}" -F'\t' '$1==p {f=1} END {exit !f}' 5_isescan_totals.tsv; then
        printf "%s\t0\t0\tNA\t0.00\n" "${prefix}" >> 5_isescan_totals.tsv
    fi
done

# Compress the output directory
zip -r 5_isescan.zip 5_isescan 5_isescan_results.tsv 5_isescan_families.tsv 5_isescan_totals.tsv
# Delete the output directory
rm -r 5_isescan

############################################################
## 5.10) IntegronFinder

# Create the output directory
mkdir -p 5_integronfinder

# Activate Conda environment
conda activate integron_finder
# Loop through a list of sample files
for file in 4_genome_annotation/*/*.fna; do
    # Extract file name
    filename=${file##*/}
    # Extract sample name
    sample=${filename%%.fna}

    # Inform current sample
    echo "IntegronFinder is processing sample: ${sample}"

    # Run main software
    # All replicons are treated as linear, which only misses an integron
    # spanning the origin of replication of a closed genome
    integron_finder \
        --cpu 4 \
        --local-max \
        --func-annot \
        --promoter-attI \
        --linear \
        --gbk \
        --pdf \
        --outdir "5_integronfinder/${sample}" \
        "${file}"
done
# Deactivate Conda environment
conda deactivate

# Concatenate results
out=5_integronfinder.tsv
# Write the header once, taken from the first file that has one, since genomes
# without integrons produce a file with no header and no data
header=$(grep -h -m1 '^ID_integron' 5_integronfinder/*/Results_Integron_Finder_*/*.integrons | head -n 1)
printf 'Genome\t%s\n' "${header}" > "$out"
for f in 5_integronfinder/*/Results_Integron_Finder_*/*.integrons; do
    # The sample name is the base name of the results file
    sample=$(basename "$f" .integrons)
    grep -v '^#' "$f" | grep -v '^ID_integron' | sed "s/^/${sample}\t/" >> "$out"
done

# Compress and delete the output directory
zip -r 5_integronfinder.zip 5_integronfinder 5_integronfinder*.tsv && rm -r 5_integronfinder

############################################################
## 5.11) CRISPRcasFinder local (CRISPR/Cas system prediction)

# Create the output directory
mkdir 5_crisprcasfinder
# Go to the output directory
cd 5_crisprcasfinder
# Copy binaries to the current directory
cp -r /db/CRISPRCasFinder/* .

# Activate Conda environment
conda activate crisprcasfinder
# Install dependencies
macsydata install -u CASFinder==3.1.0 # You only have to run this command the first time you use this software
# Loop through a list of files
for file in ../4_genome_annotation/*/*.fna; do
    prefix=$(basename "$file" .fna)
    # Run CRISPR-CasFinder
    perl CRISPRCasFinder.pl -cas -html -in "$file" -out "$prefix"
done
# Deactivate Conda environment
conda deactivate

# Remove the CRISPRCasFinder files from the current directory
rm -r CasFinder-2.0.3 ccf.environment.yml COPYING COPYRIGHT CRISPRCasFinder* crispr-cas_logo.png *.sh *.txt install_test README.md sel392v2.so singularity supplementary_files supplementary_tools

# Concatenate CRISPR-CasFinder summaries: single header, sample name as first column
> CRISPR-Cas_summary_all.tsv
header_written=0
for directory in */; do
    sample=$(basename "$directory")
    summary="${directory}TSV/CRISPR-Cas_summary.tsv"
    # Skip directories without a CRISPR-CasFinder summary
    [ -f "$summary" ] || continue
    awk -F'\t' -v OFS='\t' -v sample="$sample" -v write_header="$header_written" '
        # Skip empty lines
        /^[[:space:]]*$/ {next}
        # Header: expand the evidence-level column into four columns and keep it only once
        NR==1 {
            sub(/Evidence-levels/, "Nb_arrays_evidence-level_1\tNb_arrays_evidence-level_2\tNb_arrays_evidence-level_3\tNb_arrays_evidence-level_4")
            if (write_header == 0) print "Sample", $0
            next
        }
        {
            # Split "Nb_arrays_evidence-level_1=X,Nb_arrays_evidence-level_2=Y,..." into columns
            gsub(/,Nb/, "\tNb")
            gsub(/Nb_arrays_evidence-level_[0-9]=/, "")
            gsub(/,\t/, "\t")
            print sample, $0
        }
    ' "$summary" >> CRISPR-Cas_summary_all.tsv
    header_written=1
done

# Normalize the number of columns to the header and drop trailing ", " in the last column
awk -F'\t' -v OFS='\t' 'NR==1 {n=NF} {$1=$1; NF=n; sub(/, *$/, "", $NF); print}' \
    CRISPR-Cas_summary_all.tsv > tmp.tsv && mv tmp.tsv CRISPR-Cas_summary_all.tsv

# Leave the directory
cd ..

# Copy the summary file to main directory
cp 5_crisprcasfinder/CRISPR-Cas_summary_all.tsv 5_crisprcasfinder_summary.tsv
# Compress the output directory
zip -r 5_crisprcasfinder.zip 5_crisprcasfinder 5_crisprcasfinder_summary.tsv
# Delete the output directory
rm -r 5_crisprcasfinder

############################################################
## 5.10) PHASTEST

# Add the contig ID in the header for PHASTEST results page
for d in 4_genome_annotation/*/; do
  s="$(basename "$d")"
  mkdir -p "5_phastest/${s}"

  # Prefix each record's DEFINITION with its LOCUS name so PHASTEST shows the contig ID
  awk '
    /^LOCUS/      { acc = $2 }
    /^DEFINITION/ { sub(/^DEFINITION  /, "DEFINITION  " acc " ") }
    { print }
  ' "${d%/}/${s}.gbk" > "5_phastest/${s}/${s}_phastest.gbk"
done

# https://phastest.ca/
# Send each 5_phastest/*/*.gbk file separately

############################################################
## 6) Phylogenetic analysis
############################################################

# ############################################################
# ## 6.1A) Phylogeny outgroup - Prokka annotation

# # Create a the tab separated text file "6_assembly_ids_outgroup.tsv", containing the assembly ID and species name, one genome per line.
# # Send the file to the working directory
# # In case of using Corynebacterium diphtheriae NCTC11397 as outgroup:
# # echo -e GCA_902809765.1"\t"NCTC11397 > 6_assembly_ids_outgroup.tsv

# # Create output directory
# mkdir -p 6_phylogeny_outgroup

# # Download genome assembly
# # Activate Conda environment
# conda activate datasets
# # Download compressed dehydrated directory
# datasets download genome accession \
# --assembly-version latest \
# --include genome \
# --dehydrated \
# --inputfile 6_assembly_ids_outgroup.tsv \
# --filename genome_data.zip
# # Unzip genome_data.zip
# unzip genome_data.zip
# # Rehydrate directory
# datasets rehydrate --directory .
# # Move assembly files to 1_genomes
# mv ncbi_dataset/data/*/*.fna 6_phylogeny_outgroup
# # Remove sufix from file names and change file extension
# cd 6_phylogeny_outgroup
# rename 's/(.*?_.*?)_.*/$1.fasta/' *.fna
# cd ..
# # Delete temporary files and directory
# rm -r genome_data.zip ncbi_dataset README.md md5sum.txt
# # Rename files according to the file 1_assembly_ids.tsv
# parallel --colsep "\t" -a 6_assembly_ids_outgroup.tsv mv 6_phylogeny_outgroup/{1}.fasta 6_phylogeny_outgroup/{2}.fasta

# # Annotate outgroup genome using Prokka
# # Activate Conda environment
# conda activate prokka
# # Loop through a list of files
# for file in 6_phylogeny_outgroup/*.fasta; do
#     #Extract file name
#     filename=${file##*/}
#     #Extract sample name
#     sample=${filename%%.*}
#     prokka \
#     --cpus $(nproc --ignore=1) \
#     --addgenes \
#     --centre "" \
#     --outdir 6_phylogeny_outgroup/${sample} \
#     --prefix ${sample} \
#     $file
# done
# # Deactivate Conda environment
# conda deactivate

# # Compress the output directory
# zip -r 6_phylogeny_outgroup.zip 6_phylogeny_outgroup

############################################################
## 6.1B) Phylogeny outgroup - PGAP annotation from RefSeq database

# Create a the tab separated text file "6_assembly_ids_outgroup.tsv", containing the assembly ID and species name, one genome per line.
# Send the file to the working directory

# Download outgroup
# Create genome list (GenBank assembly ID, tabulation, strain name)
echo -e GCF_000XXXXXX.X"\t"XXXXXXX > 6_assembly_ids_outgroup.tsv

# Create output directory
mkdir -p 6_phylogeny_outgroup

# Activate Conda environment
conda activate datasets
# Download compressed and dehydrated directory
datasets download genome accession \
--assembly-version latest \
--include genome,protein,cds,gbff,gff3 \
--dehydrated \
--inputfile 6_assembly_ids_outgroup.tsv \
--filename genome_data.zip
# Unzip genome_data.zip
unzip genome_data.zip
# Rehydrate directory
datasets rehydrate --directory .
# Deactivate Conda environment
conda deactivate
# Go to the genomes directory
cd ncbi_dataset/data
# Rename files
for sample in *; do
    if [ -d "$sample" ]; then cd $sample
    mv protein.faa "$sample".faa
    mv cds_from_genomic.fna "$sample".ffn
    mv genomic.gbff "$sample".gbk
    mv genomic.gff "$sample".gff
    rename 's/(.*?_.*?)_.*/$1.fna/' *.fna
    cd ..
    fi
done
# Move genomes directories (GC*/) to ../../6_phylogeny_outgroup
mv GC*/ ../../6_phylogeny_outgroup
# Go to main directory
cd ../../
# Delete temporary files and directory
rm -r genome_data.zip ncbi_dataset README.md md5sum.txt
# Rename files according to the file 6_assembly_ids_outgroup.tsv
parallel --colsep "\t" -a 6_assembly_ids_outgroup.tsv mv 6_phylogeny_outgroup/{1} 6_phylogeny_outgroup/{2}
parallel --colsep "\t" -a 6_assembly_ids_outgroup.tsv rename 's/{1}/{2}/' 6_phylogeny_outgroup/{2}/*

# Compress the output directory
zip -r 6_phylogeny_outgroup.zip 6_phylogeny_outgroup

# ############################################################
# ## 6.2) Phylogeny using PhyloPhlAn

# # Create output directory
# mkdir -p 6_phylogeny_phylophlan/faa
# # Go to faa directory
# cd 6_phylogeny_phylophlan/faa
# # Create symbolic links of faa files to save disk space
# ln -s ../../4_genome_annotation/*/*.faa .
# ln -s ../../6_phylogeny_outgroup/*/*.faa .
# # Go to PhyloPhlAn directory
# cd ..

# # Activate Conda environment
# conda activate phylophlan
# # Generate configuration files
# phylophlan_write_default_configs.sh
# # Run PhyloPhlAn with phylophlan database and configuration file supermatrix_aa.cfg
# phylophlan --nproc $(nproc --ignore=1) -d phylophlan --diversity low -f supermatrix_aa.cfg -i faa
# # The output file faa.tre is the tree generated by FastTree and has node support values
# # Run PhyloPhlAn with amphora2 database and configuration file supermatrix_aa.cfg 
# phylophlan --nproc $(nproc --ignore=1) -d amphora2 --diversity low -f supermatrix_aa.cfg -i faa
# # The output file faa.tre is the tree generated by FastTree and has node support values
# # Deactivate Conda environment
# conda deactivate

# # Go to main directory
# cd ..


############################################################
## 6.3) Phylogeny using OrthoFinder (for small datasets)

# Create output directory
mkdir -p 6_phylogeny_orthofinder

# Create symbolic links of faa files to save disk space
ln -s $PWD/6_phylogeny_outgroup/*/*.faa 6_phylogeny_orthofinder/
ln -s $PWD/4_genome_annotation/*/*.faa 6_phylogeny_orthofinder/
# Go to OrthoFinder directory
cd 6_phylogeny_orthofinder

# Calculate and use the number open file descriptors, to avoid the error "Too many open files"
required_limit=$(ls -1 *.faa | wc -l | awk '{print $1 * $1}')
current_limit=$(ulimit -Sn)
if [ "$required_limit" -gt "$current_limit" ]; then
    echo "Increasing the number of open file descriptors to ${required_limit} to avoid the error 'Too many open files'"
    ulimit -n "$required_limit"
fi

# Activate Conda environment
conda activate orthofinder
# Run OrthoFinder using FastTree for tree inference (FASTER, ~17 minutes)
orthofinder -t $(nproc --ignore=1) -M msa -T fasttree -f . 2>&1 | tee orthofinder_fastree_stdout.log
# #Run OrthoFinder using IQTREE for tree inference (SLOWER)
# orthofinder -t $(nproc --ignore=1) -M msa -T iqtree -f . 2>&1 | tee orthofinder_iqtree_stdout.log
# Deactivate Conda environment
conda deactivate

# Go to maind directory
cd ..

# Copy species tree
recent_dir=$(ls -td 6_phylogeny_orthofinder/OrthoFinder/Results_*/ | head -n 1)
cp "${recent_dir}Species_Tree/SpeciesTree_rooted.txt" 6_phylogeny_orthofinder.nwk
# The number of single-copy genes used for the phylogeny
grep "^Species tree" 6_phylogeny_orthofinder/orthofinder_fastree_stdout.log > 6_phylogeny_orthofinder_used_genes.txt

# Compress the output directory
zip -r 6_phylogeny_orthofinder.zip \
6_phylogeny_orthofinder/OrthoFinder/Results_*/Species_Tree \
6_phylogeny_orthofinder/OrthoFinder/Results_*/MultipleSequenceAlignments/SpeciesTreeAlignment.fa \
6_phylogeny_orthofinder/orthofinder_*.log \
6_phylogeny_orthofinder/OrthoFinder/Results_*/Log.txt \
6_phylogeny_orthofinder.nwk \
6_phylogeny_orthofinder_used_genes.txt

# Delete output directory
rm -r 6_phylogeny_orthofinder

# Visualize the tree online using iTOL
# Input file: 6_phylogeny_orthofinder.nwk
# https://itol.embl.de/upload.cgi
# Reroot the tree using DSM21258
# Branch lenghts: Ignore
# Advanced -> Branch metadata display -> Bootstrap metadata: Display
# Advanced -> Branch metadata display -> Display range: 0.7 to 1
# Datasets -> Create a dataset -> Type: Text label, Label: Label name -> Create dataset
    # Paste the lines in format: Strain_name, tabulation, Color, tabulation, Label -> Update and close
    # Label size factor: 0.8x

############################################################
# 7) Comparative analysis
############################################################

############################################################
## 7.1) Pyani-plus (Calculate ANI)

# Create an output directory
mkdir -p 7_pyaniplus

# Go to directory
cd 7_pyaniplus

# Create soft links for the genomes
ln -s ../4_genome_annotation/*/*.fna .
rename s/fna$/fasta/ *.fna

# Activate Conda environment
conda activate pyani-plus
# Create database
pyani-plus fastani . --database fastani.db --create-db

# Export the ANI, coverage and other matrices as TSV
pyani-plus export-run --database fastani.db --outdir fastani_tables

# Heatmaps and distributions
pyani-plus plot-run --database fastani.db --outdir fastani_plots

# Deactivate Conda environment
conda deactivate

# Go back to working directory
cd ..

# Copy result files
cp 7_pyaniplus/fastani_plots/fastANI_identity_heatmap.png 7_pyaniplus_identity.png
cp 7_pyaniplus/fastani_tables/fastANI_identity.tsv 7_pyaniplus_identity.tsv

# Compress the output directory
zip -r 7_pyaniplus.zip 7_pyaniplus 7_pyaniplus_identity.png 7_pyaniplus_identity.tsv

# Delete output directory
rm -r 7_pyaniplus

# ############################################################
# ## 7.2) Pyani (Calculate ANI)

# # Create an output directory
# mkdir -p 7_pyani

# # Go to directory
# cd 7_pyani

# # Create soft links for the genomes
# ln -s ../4_genome_annotation/*/*.fna .
# rename s/fna$/fasta/ *.fna

# # Activate Conda environment
# conda activate pyani
# # Run pyani
# average_nucleotide_identity.py --gmethod seaborn -m ANIb -i . -o pyani -g
# # Deactivate Conda environment
# conda deactivate

# # Go back to working directory
# cd ..

# # Copy result files
# cp 7_pyani/pyani/ANIb_percentage_identity.png 7_pyani_anib.png
# cp 7_pyani/pyani/ANIb_percentage_identity.tab 7_pyani_anib.tab

# # Compress the output directory
# zip -r 7_pyani.zip 7_pyani 7_pyani_anib.png 7_pyani_anib.tab

# # Delete output directory
# rm -r 7_pyani

############################################################
## Genome-to-Denome Distace Calculator (GGDC) (calculate dDDH)
# http://ggdc.dsmz.de/

############################################################
## 7.3) PPanGGOLiN (Pangenome)

# Generate list of .gbk input files from PGAP
find $PWD/4_genome_annotation/ -name '*.gbk' | parallel echo -e "{/.}'\t'{}" > 7_gbk_list_pangenome.tsv

# Activate environment
conda activate ppanggolin
# PPanGGOLiN workflow
ppanggolin workflow --cpu $(nproc --ignore=1) --anno 7_gbk_list_pangenome.tsv -o 7_ppanggolin -f
# Rarefaction (pangenome development)
ppanggolin rarefaction --cpu $(nproc --ignore=1) -p 7_ppanggolin/pangenome.h5 -o 7_ppanggolin/rarefaction
# Tile plot with dendrogram
ppanggolin draw -p 7_ppanggolin/pangenome.h5 --tile_plot --add_dendrogram -o 7_ppanggolin/tile_plot_dendrogram
# Tile plot with no cloud partition
ppanggolin draw -p 7_ppanggolin/pangenome.h5 --tile_plot --nocloud -o 7_ppanggolin/tile_plot_no_cloud 
# Info
ppanggolin info -p 7_ppanggolin/pangenome.h5 --content > 7_ppanggolin/content.txt
ppanggolin info -p 7_ppanggolin/pangenome.h5 --metadata > 7_ppanggolin/metadata.txt
ppanggolin info -p 7_ppanggolin/pangenome.h5 --parameters > 7_ppanggolin/parameters.txt
ppanggolin info -p 7_ppanggolin/pangenome.h5 --status > 7_ppanggolin/status.txt
# Stats
ppanggolin write_pangenome -p 7_ppanggolin/pangenome.h5 --stats -o 7_ppanggolin/stats
# Fasta - All nucleotide sequences
ppanggolin fasta -p 7_ppanggolin/pangenome.h5 -o 7_ppanggolin/ --genes all -f
# Fasta - Representative nucleotide sequences
ppanggolin fasta -p 7_ppanggolin/pangenome.h5 -o 7_ppanggolin/ --gene_families all -f
# Fasta - All protein sequences
ppanggolin fasta -p 7_ppanggolin/pangenome.h5 -o 7_ppanggolin/ --proteins all -f
# Fasta - Representative protein sequences
ppanggolin fasta -p 7_ppanggolin/pangenome.h5 -o 7_ppanggolin/ --prot_families all -f
# Remove stop codons ('*') in place
sed -i '/^>/! s/\*//g' 7_ppanggolin/all_protein_families.faa

# Pangenome annotation - Directory
pandir=7_ppanggolin
anndir="$pandir/annotation"
mkdir -p "$anndir"

# Pangenome annotation - EggNOG-Mapper
mkdir -p "$anndir"/eggnogmapper
conda activate eggnog-mapper
emapper.py \
    --cpu $(nproc --ignore=1) \
    -i "$pandir"/all_protein_families.faa \
    --output all_protein_families \
    --output_dir "$anndir"/eggnogmapper
conda deactivate
grep -v '^##' "$anndir"/eggnogmapper/all_protein_families.emapper.annotations \
    > "$anndir"/eggnogmapper/all_protein_families.emapper.annotations.tsv

# Pangenome annotation - COG classifier
conda activate cogclassifier
COGclassifier \
    -t $(nproc --ignore=1) \
    -i "$pandir"/all_protein_families.faa \
    -o "$anndir"/cogclassifier
conda deactivate

# Pangenome annotation - dbCAN
mkdir -p "$anndir"/dbcan
conda activate dbcan
run_dbcan CAZyme_annotation \
    --threads $(nproc --ignore=1) \
    --db_dir /db/dbcan \
    --mode protein \
    --input_raw_data "$pandir"/all_protein_families.faa \
    --output_dir "$anndir"/dbcan
conda deactivate

# Pangenome annotation - AMR Finder
mkdir -p "$anndir"/amrfinder
conda activate amrfinder
amrfinder \
    --threads $(nproc --ignore=1) \
    --database /db/amrfinder/latest \
    --plus \
    --annotation_format prokka \
    --protein "$pandir"/all_protein_families.faa \
    --protein_output "$anndir"/amrfinder/amrfinder.faa \
    --output "$anndir"/amrfinder/amrfinder.tsv
conda deactivate

# Pangenome annotation - 
mkdir -p "$anndir"/
conda activate rgi
rgi main \
    -n $(nproc --ignore=1) \
    --clean \
    -t protein \
    -i "$pandir"/all_protein_families.faa \
    -o "$anndir"/rgi/rgi
conda deactivate

# Pangenome annotation - Diamond-VFDB
mkdir -p "$anndir"/vfdb
conda activate diamond
diamond \
    blastp \
    -p $(nproc --ignore=1) \
    --id 70 \
    --query-cover 70 \
    --evalue 1e-10 \
    --max-target-seqs 1 \
    -d /mnt/4tb_1/db/vfdb_full/vfdb_full.dmnd \
    -q "$pandir"/all_protein_families.faa \
    -o "$anndir"/vfdb/vfdb.tsv \
    -f 6 qseqid sseqid pident qcovhsp evalue bitscore mismatch gapopen qstart qend sstart send stitle
conda deactivate
awk -F'\t' \
'BEGIN{print "qseqid\tsseqid\tpident\tqcovhsp\tevalue\tbitscore\tmismatch\tgapopen\tqstart\tqend\tsstart\tsend\tstitle"} \
{print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6 "\t" $7 "\t" $8 "\t" $9 "\t" $10 "\t" $11 "\t" $12 "\t" $13}' \
"$anndir"/vfdb/vfdb.tsv \
> "$anndir"/vfdb/vfdb_header.tsv

# Compress PPanGGOLiN directory
zip -r "$pandir".zip "$pandir"
