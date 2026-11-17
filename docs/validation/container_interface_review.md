> Update, 4 November 2026: the classifier-specific FamDB dependency omitted from this initial review is corrected in compat.2. See `../REPEATMODELER_FIX.md` and `repeatmodeler_fix_validation.json`. The remaining text is the historical 2 November review.

# Container compatibility review

## Registry evidence

All 21 exact user-requested BioContainers tags were present as active tags in the public Quay API. The existing wtdbg:2.5--h577a1d6_6 tag was also present. Exact registry manifest digests, URLs, image sizes, and check timestamps are in container_registry_verification.json. These checks establish image availability; they do not establish successful tool execution.

## Required command updates found in exact upstream source

1. **FastQC 0.13.0:** its Python launcher accepts `--outdir`, but no longer defines the `-o` alias. Both FastQC invocations must use `--outdir fastqc_out`. The launcher's `-t/--threads` option is retained; its meaning is total CPU threads, with up to four threads per input file. The BioConda 0.13.0 recipe supplies Python 3 and Java >=8. Report graphs default to SVG. Legacy Phred64 inputs require `--phred64` explicitly.
   Source: https://raw.githubusercontent.com/s-andrews/FastQC/v0.13.0/fastqc
   Release notes: https://github.com/s-andrews/FastQC/releases/tag/v0.13.0
   Package recipe: https://raw.githubusercontent.com/bioconda/bioconda-recipes/master/recipes/fastqc/meta.yaml

2. **NanoPlot 1.48.0:** `--plots hex dot` is accepted but hex is explicitly ignored. Use `--plots dot` by default. Do not force `--legacy hex`: the exact 1.48.0 bundled legacy plotting source still passes `stat_func=stat` to Seaborn's `jointplot(kind="hex")`, which is incompatible with modern Seaborn; its legacy KDE branch also references removed `np.Inf`. The BioConda 1.48.0 build 1 recipe does not install Seaborn or Matplotlib or pin compatible legacy versions; if those optional imports are absent, the legacy branch silently skips output. Thus forcing legacy rendering cannot guarantee hex output and can introduce a failure. Advanced users may request legacy plots through `--nanoplot_args` in a separately validated compatible environment. The standard dot plots, length histograms, N50, and other requested QC settings remain supported. This avoids enabling a new brittle execution branch; the review did not establish which previous release first deprecated hex.
   Parser: https://raw.githubusercontent.com/wdecoster/NanoPlot/v1.48.0/nanoplot/utils.py
   Behavior: https://raw.githubusercontent.com/wdecoster/NanoPlot/v1.48.0/nanoplot/NanoPlot.py
   Exact legacy implementation: https://raw.githubusercontent.com/wdecoster/NanoPlot/v1.48.0/nanoplotter/nanoplotter_main.py
   BioConda build 1 recipe: https://raw.githubusercontent.com/bioconda/bioconda-recipes/master/recipes/nanoplot/meta.yaml

3. **RepeatMasker 4.2.4:** the old `-libdir` configuration override is absent. FamDB is a separate optional package, with a `-famdb_dir`/`FAMDB_DIR` setting pointing to the directory containing `famdb.py`. This is not a drop-in replacement for `-libdir RM_Libraries`. The pipeline's masking process uses a RepeatModeler custom `-lib` rather than a species database; this mode can avoid optional FamDB by exporting `FAMDB_DIR=''` and omitting the obsolete `-libdir`. The old Dfam_3.9 partition staging should not be claimed as actively supplying RepeatMasker 4.2.4's separate FamDB.
   Verified distribution: https://www.repeatmasker.org/RepeatMasker/RepeatMasker-4.2.4.tar.gz
   Distribution SHA256: 7407b42909c64b7ae080efb737f3f725327be81ace1ec0cd9dc13c4a503885d7 (matches BioConda recipe)
   Official change notes: https://github.com/Dfam-consortium/RepeatMasker/blob/master/CHANGELOG.md

## Other inspected command interfaces

- fastp 1.4.0 retains `-w`, `-i`, `-I`, `-o`, `-O`, `--report_title`, `-h`, and `-j`. Source: https://raw.githubusercontent.com/OpenGene/fastp/v1.4.0/src/main.cpp
- SPAdes 4.3.0 retains `--careful`, `-1`, `-2`, `-s`, `-t`, `-m`, and `-o`. Source: https://raw.githubusercontent.com/ablab/spades/v4.3.0/src/projects/spades/pipeline/spades_pipeline/options_parser.py
- chopper 0.15.0 retains stdin/stdout FASTQ usage and `-t`, `-q`, `-l`. Source: https://raw.githubusercontent.com/wdecoster/chopper/v0.15.0/src/main.rs
- BUSCO 6.1.0 retains `--download`, `--download_path`, `-i`, `-m`, `-c`, `-l`, `--out`, and `--out_path`. Its BioConda build 2 recipe explicitly requires SEPP ==4.5.5; keep the existing SEPP version pin. Sources: https://gitlab.com/ezlab/busco/-/raw/6.1.0/src/busco/run_BUSCO.py and https://raw.githubusercontent.com/bioconda/bioconda-recipes/master/recipes/busco/meta.yaml
- RepeatModeler 2.0.9 retains `-database`, `-threads`, and `-LTRStruct`. Source: https://raw.githubusercontent.com/Dfam-consortium/RepeatModeler/2.0.9/RepeatModeler

## Inventory caveat

The original uploaded pipeline did not contain a Canu process, Canu parameter, Canu Conda environment, or Canu manifest entry. Pinning the user-requested Canu image does not itself add a Canu workflow stage.

## Apptainer runtime validation

The exact official Apptainer 1.5.4 non-setuid Debian release package was downloaded, checked against its GitHub SHA256 digest, and unpacked only inside the task workspace. `--version`, `buildcfg`, an actual pull/OCI-to-SIF conversion of the requested fastp image, and `inspect --json` all succeeded. The test did not execute fastp: the relocated starter could not locate a dynamically linked library after environment sanitization, and a separate host user-namespace probe also failed because `/proc/self/uid_map` is read-only. No system installation or configuration was changed. The detailed commands, outputs, status, and artifact digests are in apptainer_1.5.4_validation.json.
