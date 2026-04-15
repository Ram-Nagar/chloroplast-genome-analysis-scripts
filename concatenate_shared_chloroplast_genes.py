import os
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# ------------------------
# USER SETTINGS
# ------------------------
input_folder = "chloroplast_genomes"   # Folder containing .gb files
output_folder = "concatenated_shared"  # Folder for results
genes_of_interest = [
"accD",
"atpA",
"atpB",
"atpE",
"atpF",
"atpH",
"atpI",
"ccsA",
"cemA",
"clpP",
"matK",
"ndhA",
"ndhB",
"ndhC",
"ndhD",
"ndhE",
"ndhF",
"ndhG",
"ndhH",
"ndhI",
"ndhJ",
"ndhK",
"petA",
"petB",
"petD",
"petG",
"petL",
"petN",
"psaA",
"psaB",
"psaC",
"psaI",
"psaJ",
"psbA",
"psbB",
"psbC",
"psbD",
"psbE",
"psbF",
"psbH",
"psbI",
"psbJ",
"psbK",
"psbL",
"psbM",
"psbN",
"psbT",
"psbZ",
"rbcL",
"rpl2",
"rpl14",
"rpl16",
"rpl20",
"rpl22",
"rpl23",
"rpl32",
"rpl33",
"rpl36",
"rpoA",
"rpoB",
"rpoC1",
"rpoC2",
"rps2",
"rps3",
"rps4",
"rps7",
"rps8",
"rps11",
"rps12",
"rps14",
"rps15",
"rps16",
"rps18",
"rps19",
"ycf1",
"ycf2",
"ycf3",
"ycf4"
    ]
# ------------------------

os.makedirs(output_folder, exist_ok=True)

# Step 1 — Extract all gene sequences
all_species_genes = {}  # {species: {gene: (nuc_seq, prot_seq)}}
all_found_genes = set()

for gb_file in os.listdir(input_folder):
    if gb_file.endswith(".gb") or gb_file.endswith(".gbk"):
        gb_path = os.path.join(input_folder, gb_file)
        print(f"Processing {gb_file} ...")

        for record in SeqIO.parse(gb_path, "genbank"):
            organism = record.annotations.get("organism", os.path.basename(gb_file).replace(".gb", ""))
            org_id = organism.replace(" ", "_")

            gene_dict = {}
            for feature in record.features:
                if feature.type == "CDS" and "gene" in feature.qualifiers:
                    gene_name = feature.qualifiers["gene"][0]
                    if gene_name in genes_of_interest:
                        # Extract nucleotide
                        nuc_seq = str(feature.location.extract(record.seq))
                        # Extract or translate protein
                        if "translation" in feature.qualifiers:
                            prot_seq = feature.qualifiers["translation"][0]
                        else:
                            try:
                                prot_seq = str(Seq(nuc_seq).translate(to_stop=True))
                            except Exception:
                                prot_seq = ""

                        gene_dict[gene_name] = (nuc_seq, prot_seq)
                        all_found_genes.add(gene_name)
            all_species_genes[org_id] = gene_dict

# Step 2 — Identify genes present in all accessions
shared_genes = set(genes_of_interest)
for species, genes in all_species_genes.items():
    shared_genes = shared_genes.intersection(genes.keys())

shared_genes = [g for g in genes_of_interest if g in shared_genes]
print(f"\n✅ Genes found in all accessions ({len(shared_genes)}): {', '.join(shared_genes)}")

if not shared_genes:
    print("❌ No gene is shared across all species. Check annotations or gene names.")
    exit()

# Step 3 — Concatenate shared genes in the same order
nuc_concat = {}
prot_concat = {}

for org, genes in all_species_genes.items():
    nuc_seq_all = ""
    prot_seq_all = ""
    for gene in shared_genes:
        nuc_seq_all += genes[gene][0]
        prot_seq_all += genes[gene][1]
    nuc_concat[org] = nuc_seq_all
    prot_concat[org] = prot_seq_all

# Step 4 — Write concatenated outputs
nuc_out = os.path.join(output_folder, "concatenated_nucleotide_shared.fasta")
prot_out = os.path.join(output_folder, "concatenated_protein_shared.fasta")

with open(nuc_out, "w") as nf, open(prot_out, "w") as pf:
    for org in sorted(nuc_concat):
        nf.write(f">{org}\n{nuc_concat[org]}\n")
        pf.write(f">{org}\n{prot_concat[org]}\n")

print("\n✅ Concatenation complete!")
print(f"→ Nucleotide supermatrix: {nuc_out}")
print(f"→ Protein supermatrix: {prot_out}")
