from Bio import SeqIO
from collections import defaultdict
import os

def extract_shared_genes(genbank_files, output_fasta="shared_genes.fasta"):
    gene_dict = defaultdict(dict)
    samples = []

    # Step 1: Parse GenBank files
    for gb_file in genbank_files:
        sample_name = os.path.basename(gb_file).split('.')[0]
        samples.append(sample_name)

        for record in SeqIO.parse(gb_file, "genbank"):
            for feature in record.features:
                if feature.type == "gene" and "gene" in feature.qualifiers:
                    gene_name = feature.qualifiers["gene"][0].lower()

                    try:
                        seq = feature.extract(record.seq)
                        gene_dict[gene_name][sample_name] = str(seq)
                    except:
                        continue

    # Step 2: Find shared genes
    num_samples = len(samples)
    shared_genes = {
        gene: seqs for gene, seqs in gene_dict.items()
        if len(seqs) == num_samples
    }

    # Step 3: Write multi-FASTA
    with open(output_fasta, "w") as out:
        for gene, seqs in shared_genes.items():
            for sample, seq in seqs.items():
                header = f">{gene}|{sample}"
                out.write(f"{header}\n{seq}\n")

    print(f"Total shared genes: {len(shared_genes)}")
    print(f"Output written to: {output_fasta}")


# Example usage
if __name__ == "__main__":
    genbank_files = [
        "sample1.gb",
        "sample2.gb",
        "sample3.gb"
    ]

    extract_shared_genes(genbank_files)
