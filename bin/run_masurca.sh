#!/usr/bin/env bash
set -euo pipefail

# GUDA MaSuRCA runner
# Arguments:
#   1  R1 path
#   2  R2 path
#   3  CPUS
#   4  MEM_MB (integer)
#   5  ULIMIT_N
#   6  JF_SIZE
#   7  PE_MEAN
#   8  PE_STDEV
#   9  CA_MEM_FRAC
#   10 EXTRA_CA (string; may contain spaces)
#   11 ALLOW_PARTIAL (true/false/1/0)

R1_IN="${1:?R1 required}"
R2_IN="${2:?R2 required}"
CPUS="${3:?CPUS required}"
MEM_MB="${4:?MEM_MB required}"
ULIM="${5:-65535}"
JF_SIZE_IN="${6:-1500000000}"
PE_MEAN="${7:-500}"
PE_STDEV="${8:-50}"
CA_MEM_FRAC="${9:-0.75}"
EXTRA_CA="${10:-}"
ALLOW_PARTIAL="${11:-false}"

# Best-effort open-file limit (CABOG can need many files)
if [[ -n "${ULIM}" ]]; then
  ulimit -n "${ULIM}" 2>/dev/null || true
fi

# Jellyfish hash size (export for any helper scripts)
if [[ -n "${JF_SIZE_IN}" ]]; then
  export JF_SIZE="${JF_SIZE_IN}"
  echo "INFO: Exported JF_SIZE=${JF_SIZE}" >&2
fi

# Transparently gunzip reads if needed (some containers mis-detect .gz)
R1="${R1_IN}"
R2="${R2_IN}"
if [[ "${R1}" == *.gz ]]; then gzip -dc "${R1}" > r1.fastq; R1="r1.fastq"; fi
if [[ "${R2}" == *.gz ]]; then gzip -dc "${R2}" > r2.fastq; R2="r2.fastq"; fi

# CABOG uses `gzip -l` while building overlap stores.
# Some minimal images ship BusyBox gzip which does NOT support -l.
# Provide a small wrapper that emulates `gzip -l` and forwards other modes.
mkdir -p bin
cat > bin/gzip <<'__GUDA_GZIP__'
#!/usr/bin/env perl
use strict; use warnings;
my @args = @ARGV;

sub is_gzip_list {
  foreach my $a (@args) { return 1 if ($a eq '-l' || $a eq '--list'); }
  return 0;
}

sub isize32 {
  my ($path) = @_;
  open(my $fh, '<', $path) or return 0;
  binmode($fh);
  seek($fh, -4, 2) or do { close($fh); return 0; };
  read($fh, my $buf, 4);
  close($fh);
  return unpack('V', $buf);  # ISIZE mod 2^32
}

if (is_gzip_list()) {
  my @files = grep { $_ !~ /^-/ } @args;
  printf "%19s%19s%7s %s\n", "compressed", "uncompressed", "ratio", "uncompressed_name";
  for my $f (@files) {
    my $c = (-e $f) ? (-s $f) : 0;
    my $u = (-e $f) ? isize32($f) : 0;
    my $ratio = 0.0;
    $ratio = 100.0 * (1.0 - ($c / $u)) if ($u && $u > 0);
    (my $name = $f) =~ s/\.gz$//;
    printf "%19d%19d%6.1f%% %s\n", $c, $u, $ratio, $name;
  }
  exit 0;
}

# Forward everything else to the container's gzip.
for my $g ('/usr/bin/gzip', '/bin/gzip') {
  exec($g, @args) if (-x $g);
}

die "gzip: not found\n";
__GUDA_GZIP__
chmod +x bin/gzip
export PATH="$PWD/bin:$PATH"

# Compute CABOG memory (more memory => fewer temp files/buckets)
# Keep a minimum to avoid absurdly small values.
CA_MEM_MB=$(awk -v m="${MEM_MB}" -v f="${CA_MEM_FRAC}" 'BEGIN{printf "%d", (m*f)}')
if [[ -z "${CA_MEM_MB}" || "${CA_MEM_MB}" -lt 32000 ]]; then CA_MEM_MB=32000; fi

CA_PARAMS="cgwErrorRate=0.15 merylMemory=${CA_MEM_MB} ovlStoreMemory=${CA_MEM_MB}"
if [[ -n "${EXTRA_CA}" ]]; then CA_PARAMS="${CA_PARAMS} ${EXTRA_CA}"; fi

echo "INFO: CA_PARAMETERS='${CA_PARAMS}'" >&2

cat > masurca.cfg <<EOF_CFG
DATA
PE= pe ${PE_MEAN} ${PE_STDEV} ${R1} ${R2}
END

PARAMETERS
GRAPH_KMER_SIZE=auto
NUM_THREADS=${CPUS}
JF_SIZE=${JF_SIZE_IN}
CA_PARAMETERS = ${CA_PARAMS}
END
EOF_CFG

# Generate assemble.sh then run it.
masurca masurca.cfg 1> masurca.stdout.log 2> masurca.stderr.log
bash assemble.sh 1> assemble.stdout.log 2> assemble.stderr.log

# Select best assembly output
cand=""
for f in \
  assembly.fasta \
  CA/primary.genome.scf.fasta \
  CA/primary.genome.scf.fasta.gz \
  CA/primary.genome.ctg.fasta \
  CA/primary.genome.ctg.fasta.gz \
  CA/final.genome.scf.fasta \
  CA/final.genome.scf.fasta.gz \
  *genome*.fasta \
  *scf*.fasta
  do
    if [[ -s "$f" ]]; then cand="$f"; break; fi
  done

# Optional fallback: emit partial output to keep pipeline moving
if [[ -z "${cand}" && ( "${ALLOW_PARTIAL}" == "true" || "${ALLOW_PARTIAL}" == "1" ) ]]; then
  for f in guillaumeKUnitigsAtLeast32bases_all.fasta work1/superReadSequences.fasta; do
    if [[ -s "$f" ]]; then
      cand="$f"
      echo "WARNING: MaSuRCA did not produce CA primary scaffolds. Falling back to: $cand" >&2
      break
    fi
  done
fi

if [[ -z "${cand}" ]]; then
  echo "ERROR: MaSuRCA output not found" >&2
  echo "--- FASTA files found (top 50) ---" >&2
  find . -maxdepth 4 -type f -name '*.fasta*' | head -n 50 >&2 || true
  echo "--- tail masurca.stderr.log ---" >&2
  tail -n 160 masurca.stderr.log >&2 || true
  if [[ -f CA/runCA1.out ]]; then
    echo "--- tail CA/runCA1.out ---" >&2
    tail -n 240 CA/runCA1.out >&2 || true
  fi
  if [[ -f CA/runCA1.err ]]; then
    echo "--- tail CA/runCA1.err ---" >&2
    tail -n 240 CA/runCA1.err >&2 || true
  fi
  if [[ -f CA/genome.ovlStore.err ]]; then
    echo "--- tail CA/genome.ovlStore.err ---" >&2
    tail -n 240 CA/genome.ovlStore.err >&2 || true
  fi
  echo "--- ulimit -n ---" >&2
  ulimit -n >&2 || true
  exit 3
fi

if [[ "${cand}" == *.gz ]]; then gzip -dc "${cand}" > assembly.fasta; else cp "${cand}" assembly.fasta; fi

