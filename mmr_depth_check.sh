#!/bin/bash
# =============================================================================
# Mismatch-repair deletion check from BAM read depth  (SGE / qsub job)
#
# For every BAM, measures read depth over MSH2, MSH3, MSH6 and MLH1 (plus UNG1 as a
# control, deleted in every strain), calls each gene DELETED / PARTIAL / PRESENT, and
# compares that with the sample's genotype in sample_genotypes.py.
#
# HOW TO RUN (from the folder holding this script, mmr_depth_check.py and sample_genotypes.py)
#   1. Edit the CONFIG section below (BAM folder, results folder, genotype file, modules).
#   2. First time only, on the login node:   bash mmr_depth_check.sh setup
#      (creates the Python environment folder venv_hpc/ here; compute nodes often lack internet)
#   3. Submit:   qsub mmr_depth_check.sh
#   4. Watch:    qstat -u $USER      tail -f mmr_depth.o<jobid>
#
# RESULTS (in the run folder printed at the end)
#   mmr_mismatches.tsv        samples whose depth disagrees with their genotype label  <- start here
#   mmr_calls_by_sample.tsv   one row per sample: call for each gene
#   mmr_calls_long.tsv        one row per sample x gene: depths, missing interval
#   mmr_genotype_vs_call.tsv  counts of calls per genotype
#   mmr_bins.tsv              depth of every 100 bp bin
#   plots/<GENE>_depth_profile.png
#   per_sample/*.bedcov       raw samtools output;  failed.txt  BAMs that could not be read
# =============================================================================

# ---- Scheduler settings (lines starting with #$ are read by qsub) ------------
#$ -N mmr_depth
#$ -S /bin/bash
#$ -cwd
#$ -j y
#$ -pe smp 8                  # CPUs. "smp" is the parallel environment name; list yours with  qconf -spl
#$ -l h_vmem=2G               # memory PER CPU; samtools needs very little
#$ -l h_rt=04:00:00           # time limit; ~5-10 s per BAM per CPU
##$ -q all.q                  # queue, only if your cluster needs one (remove one '#'); list with  qconf -sql


# =============================================================================
# CONFIG - edit these. Relative paths are relative to the folder you submit from.
# =============================================================================

# Folder with the .bam files (also searches one level of subfolders).
BAM_DIR="/path/to/your/bams"

# Results: each run gets its own new subfolder here, named <date_time>_job<id>.
OUT_BASE="outputs/mmr_depth_check"

# To RESUME a run that stopped part-way, put that run's folder here (BAMs already done are
# skipped). Leave empty ("") for a new run.
RESUME_DIR=""

# Python environment folder (the Linux counterpart of myenv on your PC). It is created
# automatically inside this folder the first time the script runs, with pandas + matplotlib.
# Nothing to install by hand. (myenv itself is Windows-only and cannot run on the cluster.)
ENV_DIR="venv_hpc"

# Cluster modules. Names differ between clusters: "module spider samtools" and
# "module spider python" list the exact names on yours.
SAMTOOLS_MODULE="samtools"
# Python used to build ENV_DIR (needs 3.9 or newer). Leave blank to let the script find one
# by itself; only fill in (with an exact name from "module spider python") if that fails.
PYTHON_MODULE=""

# Genotype labels to check against.
GENOTYPE_FILE="sample_genotypes.py"  # or e.g. /home/<you>/MayoMate/mayo/settings/sample_genotypes.py
GENOTYPE_SET="justin_set"            # which set inside genotype_dict

# Summary script (normally right beside this one).
SUMMARY_SCRIPT="mmr_depth_check.py"

# Sample names: the first NAME_CHARS characters of the BAM file name are looked up in the
# genotype file (the notebook's rule, e.g. JL581_S322_L005.bam -> JL581_S3); if that fails,
# the bare sample ID (JL581) is tried.
NAME_CHARS=8

# Reads with mapping quality below this are not counted. Use 0 if every gene comes back
# LOW_DEPTH (some CLC-exported BAMs use a different quality scale).
MIN_MAPQ=20

# =============================================================================
# END OF CONFIG - nothing below normally needs editing
# =============================================================================

set -uo pipefail
cd "${SGE_O_WORKDIR:-$PWD}"
CPUS="${NSLOTS:-4}"
JOB="${JOB_ID:-local}"
OUT_DIR="${RESUME_DIR:-${OUT_BASE}/$(date +%Y%m%d_%H%M%S)_job${JOB}}"

# --- Load modules and the Python environment ---------------------------------
if ! command -v module > /dev/null 2>&1; then
    for f in /etc/profile.d/modules.sh /usr/share/Modules/init/bash /etc/profile.d/lmod.sh; do
        [ -f "$f" ] && source "$f" && break
    done
fi
HAVE_MODULES=0; command -v module > /dev/null 2>&1 && HAVE_MODULES=1
if [ "${HAVE_MODULES}" = 1 ] && [ -n "${SAMTOOLS_MODULE}" ]; then
    module load "${SAMTOOLS_MODULE}" 2> /dev/null || echo "(could not load module ${SAMTOOLS_MODULE} - see 'module spider samtools')"
fi
# Python environment: create ENV_DIR the first time (needs internet for pip), then activate it.
env_activate_script() {   # Linux venvs use bin/, Windows ones Scripts/
    for a in "${ENV_DIR}/bin/activate" "${ENV_DIR}/Scripts/activate"; do [ -f "$a" ] && { echo "$a"; return; }; done
}
py_ok() { "$1" -c "import sys; sys.exit(sys.version_info < (3, 9))" > /dev/null 2>&1; }
newest_python() {         # newest python3.X >= 3.9 on PATH, else python3/python if >= 3.9
    local p
    for p in python3.14 python3.13 python3.12 python3.11 python3.10 python3.9 python3 python; do
        command -v "$p" > /dev/null 2>&1 && py_ok "$(command -v "$p")" && { command -v "$p"; return; }
    done
}
if [ -z "$(env_activate_script)" ]; then
    echo "=== Creating the Python environment ${ENV_DIR}/ (first run only, ~2 min) ..."
    # 1) the module named in CONFIG, 2) a Python 3.9+ already on the PATH,
    # 3) the newest "python" module the cluster offers.
    if [ "${HAVE_MODULES}" = 1 ] && [ -n "${PYTHON_MODULE}" ]; then
        module load "${PYTHON_MODULE}" 2> /dev/null || echo "(could not load module ${PYTHON_MODULE} - trying to find another Python)"
    fi
    BASE_PY=$(newest_python)
    USED_MODULE=""
    if [ "${HAVE_MODULES}" = 1 ] && [ -n "${PYTHON_MODULE}" ] && module is-loaded "${PYTHON_MODULE}" 2> /dev/null; then
        USED_MODULE="${PYTHON_MODULE}"
    fi
    if [ -z "${BASE_PY}" ] && [ "${HAVE_MODULES}" = 1 ]; then
        for m in $(module -t avail 2>&1 | grep -iE '^(python|anaconda|miniconda|miniforge)[^ ]*/[0-9]' | sed 's/(default)//' | sort -rV); do
            module load "$m" 2> /dev/null || continue
            BASE_PY=$(newest_python)
            [ -n "${BASE_PY}" ] && { echo "    using module ${m}"; USED_MODULE="$m"; break; }
            module unload "$m" 2> /dev/null
        done
    fi
    if [ -z "${BASE_PY}" ]; then
        echo "!!! no Python 3.9 or newer found to create ${ENV_DIR}."
        echo "    Run   module spider python   and put one of the names it lists in PYTHON_MODULE."
        exit 1
    fi
    echo "    base Python: ${BASE_PY} ($("${BASE_PY}" --version 2>&1))"
    if ! "${BASE_PY}" -m venv "${ENV_DIR}"; then
        rm -rf "${ENV_DIR}"; echo "!!! could not create ${ENV_DIR} with ${BASE_PY}"; exit 1
    fi
    source "$(env_activate_script)"
    if ! { python -m pip install --quiet --upgrade pip && python -m pip install --quiet pandas matplotlib; }; then
        deactivate 2>/dev/null; rm -rf "${ENV_DIR}"
        echo "!!! installing pandas + matplotlib failed. Compute nodes often have no internet:"
        echo "    run this once on the login node, then resubmit:   bash mmr_depth_check.sh setup"
        exit 1
    fi
    echo "${USED_MODULE}" > "${ENV_DIR}/.base_module"   # reloaded on later runs
    echo "=== ${ENV_DIR}/ ready"
else
    # reload the module the environment was built from (its Python may need that module's libraries)
    base_mod=$(cat "${ENV_DIR}/.base_module" 2> /dev/null || true)
    if [ -n "${base_mod}" ] && [ "${HAVE_MODULES}" = 1 ]; then
        module load "${base_mod}" 2> /dev/null || echo "(could not load module ${base_mod} that ${ENV_DIR} was built with)"
    fi
    source "$(env_activate_script)"
fi
PYTHON=$(command -v python || command -v python3)

# "bash mmr_depth_check.sh setup" only creates the environment (run it on the login node).
if [ "${1:-}" = "setup" ]; then
    "${PYTHON}" -c "import pandas, matplotlib; print('Environment OK:', '${ENV_DIR}', '- pandas', pandas.__version__, '- matplotlib', matplotlib.__version__)"
    exit $?
fi

# --- Check everything before starting (fails fast with a clear message) ------
problems=0
fail() { echo "!!! $*"; problems=1; }
[ -d "${BAM_DIR}" ]          || fail "BAM_DIR is not a folder: ${BAM_DIR}"
[ -f "${GENOTYPE_FILE}" ]    || fail "GENOTYPE_FILE not found: ${GENOTYPE_FILE}"
[ -f "${SUMMARY_SCRIPT}" ]   || fail "SUMMARY_SCRIPT not found: ${SUMMARY_SCRIPT} (submit from the folder that holds it)"
command -v samtools > /dev/null 2>&1 || fail "samtools not found: check SAMTOOLS_MODULE (${SAMTOOLS_MODULE})"
if ! "${PYTHON}" -c "import sys; sys.exit(sys.version_info < (3, 9))" 2> /dev/null; then
    fail "${PYTHON} is older than Python 3.9: set PYTHON_MODULE to a newer one, delete ${ENV_DIR}/ and resubmit"
elif ! "${PYTHON}" -c "import pandas, matplotlib" 2> /dev/null; then
    fail "${ENV_DIR} lacks pandas/matplotlib: delete the ${ENV_DIR}/ folder and run  bash mmr_depth_check.sh setup"
fi
if [ -n "${RESUME_DIR}" ] && [ ! -d "${RESUME_DIR}" ]; then fail "RESUME_DIR is not a folder: ${RESUME_DIR}"; fi
if [ -d "${BAM_DIR}" ]; then
    N_BAMS=$(find "${BAM_DIR}" -maxdepth 2 -name '*.bam' | wc -l)
    [ "${N_BAMS}" -gt 0 ] || fail "no .bam files in ${BAM_DIR}"
fi
[ "${problems}" = 0 ] || { echo "Fix the CONFIG section of mmr_depth_check.sh and resubmit."; exit 1; }

mkdir -p "${OUT_DIR}/per_sample" "${OUT_DIR}/idx" "${OUT_DIR}/bed"
echo "=== mmr_depth_check  job ${JOB} on ${HOSTNAME:-?}  $(date)  ${CPUS} CPUs"
echo "BAMs:        ${N_BAMS} in ${BAM_DIR}"
echo "Results:     ${OUT_DIR}"
echo "Genotypes:   ${GENOTYPE_FILE} [${GENOTYPE_SET}]"
echo "Python:      ${PYTHON} ($("${PYTHON}" --version 2>&1))"
echo "samtools:    $(samtools --version | head -1)"
echo "MIN_MAPQ=${MIN_MAPQ}  NAME_CHARS=${NAME_CHARS}"

# --- Genes -------------------------------------------------------------------
# name  chromosome  start  end   (1-based, inclusive; standard S288C R64-4-1, from data/orf_coding.fasta)
# The lab reference S288C_reference_sequencewoUra3wUra329wNAT.fa has the 2,723 bp ura3-29 reporter
# inserted in chrIII at 211,813, so everything after it on chrIII (MSH3) sits 2,723 bp later.
# Each BAM's chrIII length (header) tells which reference it was aligned to, and MSH3 is shifted
# automatically: 316,620 bp = standard R64 (no shift); 319,343 bp = lab reference (+2,723).
GENES="UNG1 XIII 229734 230813;MSH2 XV 147382 150276;MSH3 III 276764 279820;MSH6 IV 640109 643837;MLH1 XIII 594886 597195"
CHR3_R64_LEN=316620; REPORTER_POS=211813; REPORTER_LEN=2723
WINDOW=1500   # bp shown on each side of the ORF
BIN=100       # bin size, bp

# --- One BAM: index if needed, build its regions, measure depth ----------------
process_bam() {
    local bam="$1"
    local name; name=$(basename "${bam}" .bam)
    local out="${OUT_DIR}/per_sample/${name}.bedcov"
    [ -s "${out}" ] && return 0                              # already done (resumed run)

    # Index: use an existing one, else make one next to the BAM, else in OUT_DIR/idx.
    local target="${bam}"
    if [ ! -f "${bam}.bai" ] && [ ! -f "${bam%.bam}.bai" ] && [ ! -f "${bam}.csi" ]; then
        if ! samtools index "${bam}" 2>/dev/null; then
            samtools index "${bam}" "${OUT_DIR}/idx/${name}.bai" \
                || { echo "${bam}	could not index" >> "${OUT_DIR}/failed.txt"; return 0; }
            target="${bam}##idx##${OUT_DIR}/idx/${name}.bai"
        fi
    fi

    # Regions, using the contig names this BAM uses (ref|NC_001147|, NC_001147.6, chrXV, XV, chr15 ...).
    local bed="${OUT_DIR}/bed/${name}.bed"
    samtools view -H "${bam}" | awk -v genes="${GENES}" -v W="${WINDOW}" -v B="${BIN}" \
            -v R64LEN="${CHR3_R64_LEN}" -v RPOS="${REPORTER_POS}" -v RLEN="${REPORTER_LEN}" '
        BEGIN { acc["III"]="NC_001135"; acc["IV"]="NC_001136"; acc["XIII"]="NC_001145"; acc["XV"]="NC_001147"
                num["III"]=3; num["IV"]=4; num["XIII"]=13; num["XV"]=15 }
        $1 == "@SQ" { sn = ""; ln = 0
                      for (i = 2; i <= NF; i++) { if ($i ~ /^SN:/) sn = substr($i, 4); if ($i ~ /^LN:/) ln = substr($i, 4) + 0 }
                      names[++n] = sn; len[sn] = ln }
        END {
            ng = split(genes, gl, ";")
            for (k = 1; k <= ng; k++) {
                split(gl[k], f, " "); g = f[1]; key = f[2]; s = f[3] + 0; e = f[4] + 0
                rom = tolower(key); c = ""
                for (j = 1; j <= n; j++) {
                    low = tolower(names[j])
                    if (index(names[j], acc[key]) || low == rom || low == "chr" rom || low == "chromosome" rom \
                        || low == num[key] || low == "chr" num[key]) { c = names[j]; break }
                }
                if (c == "") { print "no contig for chromosome " key " (" g ")" > "/dev/stderr"; continue }
                if (key == "III" && len[c] == R64LEN + RLEN && s >= RPOS) { s += RLEN; e += RLEN }   # lab reference
                else if (key == "III" && len[c] != R64LEN) {
                    print "chrIII is " len[c] " bp: neither R64 nor the lab reference; " g " coordinates may be wrong" > "/dev/stderr" }
                print c "\t0\t" len[c] "\t" g "|chrom"
                print c "\t" s - 1 "\t" e "\t" g "|orf"
                for (b = s - W; b < e + W; b += B) print c "\t" b - 1 "\t" b - 1 + B "\t" g "|bin|" b
            }
        }' > "${bed}"
    if [ ! -s "${bed}" ]; then
        echo "${bam}	no matching chromosome names in BAM header" >> "${OUT_DIR}/failed.txt"; return 0
    fi

    # -j: don't count deletions/ref skips as depth.  Write to .tmp first so a killed job never leaves half a file.
    if samtools bedcov -Q "${MIN_MAPQ}" -j "${bed}" "${target}" > "${out}.tmp" 2> "${out}.err"; then
        mv "${out}.tmp" "${out}"; rm -f "${out}.err"
    else
        echo "${bam}	bedcov failed: $(head -c 300 "${out}.err" | tr '\n' ' ')" >> "${OUT_DIR}/failed.txt"
        rm -f "${out}.tmp"
    fi
}
export -f process_bam
export OUT_DIR GENES WINDOW BIN MIN_MAPQ CHR3_R64_LEN REPORTER_POS REPORTER_LEN

# --- Step 1: depth for all BAMs, CPUS at a time --------------------------------
find "${BAM_DIR}" -maxdepth 2 -name '*.bam' -print0 \
    | xargs -0 -P "${CPUS}" -I{} bash -c 'process_bam "$1"' _ {}

N_DONE=$(find "${OUT_DIR}/per_sample" -maxdepth 1 -name '*.bedcov' | wc -l)
echo "Step 1 done: depth measured for ${N_DONE}/${N_BAMS} BAMs ($(date))"
[ -s "${OUT_DIR}/failed.txt" ] && { echo "!!! some BAMs failed, see ${OUT_DIR}/failed.txt:"; head "${OUT_DIR}/failed.txt"; }

# --- Step 2: calls, comparison with genotypes, plots ---------------------------
export MPLBACKEND=Agg PYTHONIOENCODING=utf-8
status=0
"${PYTHON}" "${SUMMARY_SCRIPT}" "${OUT_DIR}" --name-chars "${NAME_CHARS}" \
    --genotype-file "${GENOTYPE_FILE}" --genotype-set "${GENOTYPE_SET}" || status=1

cp -p "mmr_depth.o${JOB}" "${OUT_DIR}/" 2>/dev/null
echo "Finished $(date). Results: ${OUT_DIR}"
exit ${status}
