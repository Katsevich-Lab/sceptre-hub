#!/bin/sh
# Build the site in a disposable copy. Each format's overview runs separately
# so its R and Python examples can use their own paths and package libraries.
# The Validation page reports the results of the verification suites, so run
# verify/run.sh in both folders first. Rendering needs Quarto, R with knitr and
# reticulate, and the Python named in SCEPTRE_FORMAT_PYTHON (default: python3). The analysis
# format's overview reads an example into a sceptre_object, so R also needs
# sceptre 0.99.1. Run from anywhere.
set -e
cd "$(dirname "$0")"
export LANG=en_US.UTF-8
export RETICULATE_PYTHON="${SCEPTRE_FORMAT_PYTHON:-$(command -v python3)}"
Rscript -e 'if (!requireNamespace("sceptre", quietly = TRUE) || packageVersion("sceptre") != "0.99.1") stop("Rendering the analysis example needs sceptre 0.99.1.", call. = FALSE)'
rm -rf _work _site
mkdir _work
cp _quarto.yml index.md rules.lua site.css _work/
mkdir _work/file-formats
# the roadmap: its heading becomes the page title, the page is full width for
# its tables and work plan, the link to the work plan becomes the drawing, an
# HTML block whose steps show their details and open their issues, and its
# links to the format folders go to their pages
[ "$(head -n 1 ../ROADMAP.md)" = "# SCEPTRE roadmap" ] || { echo "ROADMAP.md does not start with its heading." >&2; exit 1; }
python3 ../roadmap/build_diagram.py --fragment _work/work-plan.html
{ printf '```{=html}\n'; cat _work/work-plan.html; printf '```\n'; } > _work/work-plan.block
grep -q '^\[The work plan is drawn' ../ROADMAP.md || { echo "ROADMAP.md does not link to the work plan." >&2; exit 1; }
printf -- '---\ntitle: Roadmap\npage-layout: full\ntoc: false\n---\n' > _work/roadmap.qmd
sed -e '1d' \
    -e '/^\[The work plan is drawn/{r _work/work-plan.block' -e 'd;}' \
    -e 's|(perturb-seq-data-format/)|(file-formats/index.md#data)|g' \
    -e 's|(sceptre-analysis-format/)|(file-formats/index.md#analysis)|g' ../ROADMAP.md >> _work/roadmap.qmd
rm _work/work-plan.html _work/work-plan.block
for format in perturb-seq-data-format sceptre-analysis-format; do
    if [ ! -d "../$format/verify/out/results" ]; then
        echo "Run $format/verify/run.sh first: Validation reports its results." >&2
        exit 1
    fi
    mkdir "_work/file-formats/$format"
    (cd "../$format" && tar -cf - --exclude ./rlib .) | (cd "_work/file-formats/$format" && tar -xf -)
    [ -d "../$format/rlib" ] && ln -s "$(cd "../$format/rlib" && pwd)" "_work/file-formats/$format/rlib"
    (cd "_work/file-formats/$format" && Rscript -e '
        knitr::opts_chunk$set(message = FALSE, warning = FALSE, error = FALSE, comment = NA)
        knitr::knit("overview.qmd", output = "overview.md", quiet = TRUE)')
done
python3 formats.py
quarto render _work
mv _work/_site _site
python3 formats.py --redirects
rm -rf _work
