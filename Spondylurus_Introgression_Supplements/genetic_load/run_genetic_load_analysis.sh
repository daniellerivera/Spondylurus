#!/bin/bash
# Calculates per-sample genetic load from a SnpEff-annotated VCF.
# Variants are weighted by annotated effect (loss-of-function 1.0, splice 0.9,
# in-frame indel 0.8, missense 0.6, UTR/retained 0.1, unclassified 0.2;
# synonymous and non-coding excluded). Homozygous alternate genotypes add the
# full weight to realized and total load; heterozygous genotypes add half the
# weight to masked load and the full weight to total load.
# Load ratio = realized load / total load.
# Outputs are written to genetic_load_analysis/.

VCF_FILE="snpEff/clean_samples_annotated.vcf.gz"
OUTPUT_DIR="genetic_load_analysis"
mkdir -p "$OUTPUT_DIR"

if [ ! -f "$VCF_FILE" ]; then
    echo "VCF not found: $VCF_FILE"
    exit 1
fi

# sample names
bcftools query -l "$VCF_FILE" > "$OUTPUT_DIR/sample_names.txt"
mapfile -t SAMPLES < "$OUTPUT_DIR/sample_names.txt"
N_SAMPLES=${#SAMPLES[@]}

# variants with annotations and genotypes
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/ANN[\t%GT]\n' "$VCF_FILE" \
    > "$OUTPUT_DIR/variants_with_annotations.tsv"

# variant weights
awk -F'\t' '
BEGIN {
    OFS=","
    print "CHROM,POS,REF,ALT,snpeff_effect,weight,impact_category,variant_type"
}
{
    effect="unknown"
    if (match($5, /\|([^|]+)\|/, arr)) effect = arr[1]

    weight=0.2; category="UNKNOWN"; type="Unclassified"
    if (effect ~ /stop_gained|nonsense_mediated_decay|frameshift_variant/) {
        weight=1.0; category="HIGH"; type="Loss-of-function"
    } else if (effect ~ /splice_acceptor_variant|splice_donor_variant/) {
        weight=0.9; category="HIGH"; type="Splice-disrupting"
    } else if (effect ~ /inframe_insertion|inframe_deletion/) {
        weight=0.8; category="MODERATE"; type="In-frame indels"
    } else if (effect ~ /missense_variant/) {
        weight=0.6; category="MODERATE"; type="Missense"
    } else if (effect ~ /start_retained_variant|stop_retained_variant|5_prime_UTR_variant|3_prime_UTR_variant/) {
        weight=0.1; category="LOW"; type="UTR/retained"
    } else if (effect ~ /synonymous_variant/) {
        weight=0.0; category="EXCLUDED"; type="Synonymous"
    } else if (effect ~ /intergenic_region|intron_variant|upstream_gene_variant|downstream_gene_variant/) {
        weight=0.0; category="EXCLUDED"; type="Non-coding"
    }
    print $1, $2, $3, $4, effect, weight, category, type
}' "$OUTPUT_DIR/variants_with_annotations.tsv" > "$OUTPUT_DIR/variant_weights.csv"

# per-sample genetic load
awk -F'\t' -v n="$N_SAMPLES" -v snames="${SAMPLES[*]}" '
BEGIN {
    split(snames, sample_names, " ")
}
{
    effect = "unknown"
    if (match($5, /\|([^|]+)\|/, arr)) effect = arr[1]

    weight = 0.2
    if (effect ~ /stop_gained|nonsense_mediated_decay|frameshift_variant/)      weight = 1.0
    else if (effect ~ /splice_acceptor_variant|splice_donor_variant/)           weight = 0.9
    else if (effect ~ /inframe_insertion|inframe_deletion/)                     weight = 0.8
    else if (effect ~ /missense_variant/)                                       weight = 0.6
    else if (effect ~ /start_retained_variant|stop_retained_variant|5_prime_UTR_variant|3_prime_UTR_variant/) weight = 0.1
    else if (effect ~ /synonymous_variant/)                                     weight = 0.0
    else if (effect ~ /intergenic_region|intron_variant|upstream_gene_variant|downstream_gene_variant/) weight = 0.0

    if (weight == 0) next

    for (i = 1; i <= n; i++) {
        gt = $(i + 5)
        if (gt == "1/1" || gt == "1|1") {
            realized[i] += weight
            total[i]    += weight
            count[i]++
        } else if (gt == "0/1" || gt == "1/0" || gt == "0|1" || gt == "1|0") {
            masked[i] += weight * 0.5
            total[i]  += weight
            count[i]++
        }
    }
}
END {
    print "sample,realized_load,masked_load,total_load,load_ratio,variant_count"
    for (i = 1; i <= n; i++) {
        r = realized[i] + 0
        m = masked[i] + 0
        t = total[i] + 0
        c = count[i] + 0
        ratio = (t > 0) ? r / t : 0
        printf "%s,%.6f,%.6f,%.6f,%.6f,%d\n", sample_names[i], r, m, t, ratio, c
    }
}' "$OUTPUT_DIR/variants_with_annotations.tsv" > "$OUTPUT_DIR/genetic_load_results.csv"

# variant counts by category
awk -F',' 'NR > 1 {count[$7]++} END {
    print "impact_category,count"
    for (cat in count) print cat "," count[cat]
}' "$OUTPUT_DIR/variant_weights.csv" > "$OUTPUT_DIR/variant_summary.csv"

# run metadata
TOTAL_VARIANTS=$(wc -l < "$OUTPUT_DIR/variants_with_annotations.tsv")
{
    echo "parameter,value"
    echo "total_variants,$TOTAL_VARIANTS"
    echo "total_samples,$N_SAMPLES"
    echo "analysis_date,$(date +%Y-%m-%d)"
} > "$OUTPUT_DIR/metadata.csv"
