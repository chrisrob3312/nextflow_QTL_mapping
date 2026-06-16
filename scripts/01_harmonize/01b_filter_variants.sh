#!/usr/bin/env bash
# Variant-level QC on the imputed VCF:
#  - subset to harmonized samples
#  - drop sites with INFO/R2 < threshold
#  - keep biallelic SNPs
#  - global MAF filter
#  - emit per-stratum MAF-passing site lists for stratified runs
#
# Output:
#   results/01_harmonize/genotypes.qc.vcf.gz (+ .tbi)
#   results/01_harmonize/sites_by_stratum/<STRATUM>.sites.tsv

SCRIPT_NAME="01b_filter_variants"
source "${PROJ_DIR:?set PROJ_DIR before running}/config/params.sh"
source "${BIN_DIR}/common.sh"
stage_log "${SCRIPT_NAME}"

require_file "${INPUT_VCF}"
require_file "${SAMPLE_MANIFEST}"
require_cmd "${BCFTOOLS}"
require_cmd "${PLINK2}"

OUT="${RESULTS_DIR}/01_harmonize"
KEEP="${OUT}/samples_kept.txt"
require_file "${KEEP}"

mkout "${OUT}/sites_by_stratum"

awk -F'\t' -v keep="${KEEP}" '
    BEGIN { while ((getline s < keep) > 0) k[s]=1 }
    NR>1 && ($1 in k) { print $2 }
' "${SAMPLE_MANIFEST}" > "${OUT}/vcf_ids_kept.txt"

R2_EXPR="INFO/R2>=${IMPUTE_R2_MIN}"
if ! "${BCFTOOLS}" view -h "${INPUT_VCF}" | grep -q 'ID=R2,'; then
    warn "INFO/R2 not present; falling back to INFO/INFO if available"
    if "${BCFTOOLS}" view -h "${INPUT_VCF}" | grep -q 'ID=INFO,'; then
        R2_EXPR="INFO/INFO>=${IMPUTE_R2_MIN}"
    else
        warn "no imputation quality field found; skipping R2 filter"
        R2_EXPR=""
    fi
fi

GLOBAL_VCF="${OUT}/genotypes.qc.vcf.gz"
FILTERS=( -m2 -M2 -v snps -q "${MAF_GLOBAL}:minor" )
[[ -n "${R2_EXPR}" ]] && FILTERS+=( -e "!(${R2_EXPR})" )

"${BCFTOOLS}" view --threads "${THREADS}" -S "${OUT}/vcf_ids_kept.txt" --force-samples "${INPUT_VCF}" -Ou \
  | "${BCFTOOLS}" view --threads "${THREADS}" "${FILTERS[@]}" -Oz -o "${GLOBAL_VCF}"
"${TABIX}" -f -p vcf "${GLOBAL_VCF}"

IFS=',' read -ra STRATA_ARR <<< "${STRATA}"
for s in "${STRATA_ARR[@]}"; do
    awk -F'\t' -v s="$s" -v keep="${KEEP}" '
        BEGIN { while ((getline x < keep) > 0) k[x]=1 }
        NR>1 && ($1 in k) && $9==s { print $2 }
    ' "${SAMPLE_MANIFEST}" > "${OUT}/sites_by_stratum/${s}.samples.txt"

    n=$(wc -l < "${OUT}/sites_by_stratum/${s}.samples.txt")
    if (( n < MIN_N_PER_STRATUM )); then
        warn "stratum ${s} N=${n} < MIN_N_PER_STRATUM=${MIN_N_PER_STRATUM}; flagged"
        echo "${s}	${n}	below_min" >> "${OUT}/stratum_status.tsv"
        continue
    fi
    echo "${s}	${n}	ok" >> "${OUT}/stratum_status.tsv"

    "${BCFTOOLS}" view --threads "${THREADS}" -S "${OUT}/sites_by_stratum/${s}.samples.txt" \
        --force-samples "${GLOBAL_VCF}" -Ou \
      | "${BCFTOOLS}" +fill-tags -Ou -- -t MAF \
      | "${BCFTOOLS}" view -e "MAF<${MAF_STRATUM}" -Ou \
      | "${BCFTOOLS}" query -f '%CHROM\t%POS\t%ID\n' \
      > "${OUT}/sites_by_stratum/${s}.sites.tsv"
done

log "wrote ${GLOBAL_VCF} and per-stratum site lists"
