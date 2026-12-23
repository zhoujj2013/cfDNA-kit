# subsampling
ls ../out/*/*/*.rmdup.bam | while read line; do echo "THREADS=32 SEED=123 sh ./subsample_1M_pairs.sh $line $(basename $line)";done > get_bam.sh;

# check the range count across genome
DENOM=range MIN_MAPQ=30 EXCLUDE_CHRS=chrM,MT,chrX,chrY THREADS=16 sh ./calc_cfdna_len_cpm.sh bam.lst cfdna_len_cpm.tsv

#cut -f 1 ../samples.lst | while read line; do echo -e "$line\t$line.sorted.rmdup.bam";done > bam.lst;

# check chrM, chrY, chrX for comfirming sex information
python3 calc_cfdna_chr_len_cpm.py bam.lst -o chrM_vs_auto_cpm.tsv --target-chrs chrM --denom genome --exclude-chrs chrM,chrX,chrY --min-mapq 30 --bins "50-500,1-50,51-150,151-220,221-400" --workers 4 --threads 16
python3 calc_cfdna_chr_len_cpm.py bam.lst -o chrY_vs_auto_cpm.tsv --target-chrs chrY --denom genome --exclude-chrs chrM,chrX,chrY --min-mapq 30 --bins "50-500" --workers 4 --threads 16
python3 calc_cfdna_chr_len_cpm.py bam.lst -o chrX_vs_auto_cpm.tsv --target-chrs chrX --denom genome --exclude-chrs chrM,chrX,chrY --min-mapq 30 --bins "50-500" --workers 4 --threads 16

# explore cfDNA len difference across different region set
python3 calc_cfdna_bed_len_stats.py bam.lst test.bed -p results/test --bins "50-500,50-150,151-220,221-400" --exclude-chrs "chrM,chrY,chrX" --min-mapq 30 --workers 4 --threads 16 --ratio-pseudocount 0.01 --fc-pseudocount 0.01


