#!/bin/sh
# Builds the SCEPTRE site in site/_site: a home page, the roadmap, under
# file-formats/ the two formats, and the pysceptre mirror list. The sources are
# index.md here, ROADMAP.md with the work plan drawn by roadmap/build_diagram.py,
# the files of the two format folders: SPEC.md and RATIONALE.md, rendered as
# they are, and overview.qmd, which is run, and the mirror list in
# pysceptre-mirror/. The folders are copied to a work folder and rendered there
# as one Quarto website, so nothing is written into them and no HTML of the site
# is kept in the repository.
#
# The overviews report the results of the verification suites, so run
# verify/run.sh in both folders first. Rendering needs Quarto, R with knitr and
# reticulate, and the Python named in SCEPTRE_FORMAT_PYTHON (default: python3). The analysis
# format's overview reads an example into a sceptre_object, so R also needs
# sceptre 0.99.1. Run from anywhere.
set -e
cd "$(dirname "$0")"
export LANG=en_US.UTF-8
export RETICULATE_PYTHON="${SCEPTRE_FORMAT_PYTHON:-$(command -v python3)}"
Rscript -e 'if (!requireNamespace("sceptre", quietly = TRUE) || packageVersion("sceptre") != "0.99.1") stop("The overview of the analysis format needs sceptre 0.99.1.", call. = FALSE)'
rm -rf _work _site
mkdir _work
cp _quarto.yml index.md rules.lua site.css _work/
mkdir _work/file-formats
cp file-formats.md _work/file-formats/index.md
# the roadmap: its heading becomes the page title, the page is full width for
# its tables and work plan, the work plan is drawn as an HTML block whose steps
# show their details, and its links to the format folders
# and the mirror list go to their pages
[ "$(head -n 1 ../ROADMAP.md)" = "# SCEPTRE roadmap" ] || { echo "ROADMAP.md does not start with its heading." >&2; exit 1; }
python3 ../roadmap/build_diagram.py --svg _work/work-plan.svg --fragment _work/work-plan.html
cmp -s _work/work-plan.svg ../roadmap/work-plan.svg || { echo "roadmap/work-plan.svg is out of date: run python3 roadmap/build_diagram.py." >&2; exit 1; }
{ printf '```{=html}\n'; cat _work/work-plan.html; printf '```\n'; } > _work/work-plan.block
grep -q '^!\[The work plan' ../ROADMAP.md || { echo "ROADMAP.md does not show the work plan." >&2; exit 1; }
printf -- '---\ntitle: Roadmap\npage-layout: full\ntoc: false\n---\n' > _work/roadmap.qmd
sed -e '1d' \
    -e '/^!\[The work plan/{r _work/work-plan.block' -e 'd;}' \
    -e 's#^The steps, what each covers and when it is done are listed in$#Hover over or tap a step to see what it covers and when it is done. The steps are listed in#' \
    -e 's#(roadmap/build_diagram.py)#(https://github.com/Katsevich-Lab/sceptre-hub/blob/main/roadmap/build_diagram.py)#g' \
    -e 's#(perturb-seq-data-format/)#(file-formats/perturb-seq-data-format/overview.qmd)#g' \
    -e 's#(sceptre-analysis-format/)#(file-formats/sceptre-analysis-format/overview.qmd)#g' \
    -e 's#(pysceptre-mirror/)#(pysceptre-mirror/overview.qmd)#g' ../ROADMAP.md >> _work/roadmap.qmd
rm _work/work-plan.svg _work/work-plan.html _work/work-plan.block
for format in perturb-seq-data-format sceptre-analysis-format; do
    if [ ! -d "../$format/verify/out/results" ]; then
        echo "Run $format/verify/run.sh first: the overview reports its results." >&2
        exit 1
    fi
    mkdir "_work/file-formats/$format"
    (cd "../$format" && tar -cf - --exclude ./rlib .) | (cd "_work/file-formats/$format" && tar -xf -)
    [ -d "../$format/rlib" ] && ln -s "$(cd "../$format/rlib" && pwd)" "_work/file-formats/$format/rlib"
done
# the badges of the file formats page carry each format's version, as its specification states it
for format in perturb-seq-data-format sceptre-analysis-format; do
    version="$(sed -n 's/^\*\*Version \(.*\)\.\*\*$/\1/p' "../$format/SPEC.md" | head -n 1)"
    [ -n "$version" ] || { echo "No version line in $format/SPEC.md." >&2; exit 1; }
    label="$(printf 'version %s' "${version%%,*}" | sed -e 's/ /%20/g' -e 's/(/%28/g' -e 's/)/%29/g')"
    sed -i.bak "s/{{version $format}}/$label/" _work/file-formats/index.md
done
rm _work/file-formats/index.md.bak
# the mirror list: its page shows mirror.json and the latest signature check
(cd ../pysceptre-mirror && tar -cf - --exclude ./mirror-data.js .) | (mkdir _work/pysceptre-mirror && cd _work/pysceptre-mirror && tar -xf -)
python3 ../pysceptre-mirror/build_page_data.py --out _work/pysceptre-mirror/mirror-data.js
quarto render _work
mv _work/_site _site
rm -rf _work
