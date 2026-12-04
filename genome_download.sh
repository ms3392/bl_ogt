#Go to https://bacdive.dsmz.de/advsearch?fg%5B0%5D%5Bgc%5D=OR&fg%5B0%5D%5Bfl%5D%5B0%5D%5Bfd%5D=INSDC+genome+accesion&fg%5B0%5D%5Bfl%5D%5B0%5D%5Bfo%5D=contains&fg%5B0%5D%5Bfl%5D%5B0%5D%5Bfv%5D=*&fg%5B0%5D%5Bfl%5D%5B0%5D%5Bfvd%5D=sequence_genomes-insdc_acc-7&fg%5B0%5D%5Bfl%5D%5B2%5D=AND&fg%5B0%5D%5Bfl%5D%5B1%5D%5Bfd%5D=Temperature&fg%5B0%5D%5Bfl%5D%5B1%5D%5Bfo%5D=equal&fg%5B0%5D%5Bfl%5D%5B1%5D%5Bfv%5D=*&fg%5B0%5D%5Bfl%5D%5B1%5D%5Bfvd%5D=culture_temp-temp-3 and click "Download table as csv"; it will be downloaded as advsearch_bacdive_{DATE}.csv

#Fill down accession numbers for those with multiple listed OGTs
awk -F\\t '{for (i=1;i<=NF;++i) if ($i != "") a[i] = $i; if (na < NF) na = NF; for (i=1;i<na;++i) printf "%s\t", a[i] printf "%s\n", a[na];}' advsearch_bacdive_{DATE}.csv

#Remove rows with an indefinite OGT
awk '$7 !~ /-/ || /</ || />/' advsearch_bacdive_{DATE}.csv > temp.csv && mv temp.csv advsearch_bacdive_{DATE}.csv

#Remove duplicate entries with the same accession number (arbitrary OGT selection)
awk '!a[$6]++' advsearch_bacdive_{DATE}.csv > temp.csv && mv temp.csv advsearch_bacdive_{DATE}.csv

#Extract all accession numbers for genome download
tail -n +2 advsearch_bacdive_{DATE}.csv | cut -d',' -f6 | tr -d '\r"' | sed 's/^ *//;s/ *$//' | sort -u | grep -v '^$' > accessions.txt

#Download and unzip genomes from NCBI (requires NCBI's datasets tool)
datasets download genome accession --inputfile accessions.txt --include genome --filename genomes.zip
unzip genomes.zip -d genomes

#Extract genome fasta files to unique directory
mkdir -p all_genomes
cp ./genomes/ncbi_dataset/data/GCA*/*.fna ./all_genomes
