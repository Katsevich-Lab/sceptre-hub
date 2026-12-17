"""Build the interactive analysis tree from the worked example and spec/tables.json."""
import html
import json
import sys

import anndata as ad
import pyarrow.parquet as pq

sys.path.insert(0, "../perturb-seq-data-format")
import overview_tools as nt

# The overview sets the example path and the table definitions before rendering.
ANALYSIS = table_spec = None

RECORDS = {
    "set_analysis_parameters": "How the model and tests are specified",
    "assign_grnas": "How guides were assigned",
    "run_qc": "Exclusion counts by reason and QC criteria",
    "run_calibration_check": "How calibration was assessed",
    "run_discovery_analysis": "Cutoff for calling discoveries",
}


# Names shared by several stages have one definition. QC exclusion counts
# have their own scope because n_umis and p_mito also name measurements.
FIELDS = {
    "analysis_format": "Version of the analysis folder format.",
    "software": "Software that first created the analysis.",
    "software_version": "Version of that software at creation.",
    "response_modality": "Name of the modality whose features are tested.",
    "dataset_id": nt.DATASET_ID,
    "settings": "Parameters used by this stage.",
    "moi": "Multiplicity of infection preset used for analysis defaults.",
    "formula": "Covariate formula for the response model.",
    "side": "Direction of the alternative hypothesis.",
    "grna_integration_strategy": "How guides for the same target are combined or tested separately.",
    "control_group": "Which cells serve as controls for a perturbation.",
    "resampling_mechanism": "How null samples are generated, by conditional randomization or permutation.",
    "resampling_approximation": "Whether to approximate the resampled null distribution with a skew-normal curve.",
    "multiple_testing_method": "Correction applied across the tested pairs.",
    "multiple_testing_alpha": "Error level for the multiple-testing procedure.",
    "B1": "Number of resamples for the initial empirical test.",
    "B2": "Number of resamples for the skew-normal fit when attempted.",
    "B3": "New draws for the final empirical test. Zero reuses available draws. The latest recorded budget applies.",
    "method": "Method used to assign guides to cells.",
    "hyperparameters": "Settings specific to the assignment method.",
    "threshold": "Minimum guide UMI count for a positive assignment under thresholding.",
    "n_nonzero_trt_thresh": "Minimum treated cells with a nonzero response.",
    "n_nonzero_cntrl_thresh": "Minimum control cells with a nonzero response.",
    "response_n_umis_range": "Lower and upper quantiles for retaining cells by total response UMI count.",
    "response_n_nonzero_range": "Lower and upper quantiles for retaining cells by number of detected responses.",
    "p_mito_threshold": "Maximum mitochondrial count fraction when available.",
    "cells_removed": "Six required exclusion counts. Reasons can overlap.",
    "calibration_group_size": "Number of non-targeting guides in each calibration group.",
    "n_calibration_pairs": "Requested number of negative-control pairs.",
    "significance_threshold": "Largest raw p-value called significant after correction, or `null` if none qualified.",
    "cell_id": nt.CELL_ID,
    "cell_cycle": "Cell-cycle phase.",
    "assignment_flagged": "Whether the assignment method flagged the cell for QC exclusion.",
    "in_use": "Whether the cell passed cell-level QC.",
    "grna_target": "Target of the guides, or a calibration group of non-targeting guide IDs joined by `&`.",
    "response_id": "Feature identifier in the response modality.",
    "n_nonzero_trt": "Treated cells with a nonzero response after cell-level QC.",
    "n_nonzero_cntrl": "Control cells with a nonzero response after cell-level QC.",
    "pass_qc": "Whether the pair meets both nonzero-cell thresholds.",
    "p_value": "Raw p-value before multiple-testing correction.",
    "fold_change": "Observed divided by fitted response totals in treated cells.",
    "se_fold_change": "Standard error of the fold-change estimate.",
    "log_2_fold_change": "Base-two logarithm of the fold change.",
    "stage": "Step that produced the p-value (1 initial empirical, 2 skew-normal, 3 final empirical).",
    "z_orig": "Test statistic for the observed assignments.",
    "xi": "Location of the fitted skew-normal null distribution.",
    "omega": "Scale of the fitted skew-normal null distribution.",
    "alpha": "Shape of the fitted skew-normal null distribution.",
    "z_null": "List of test statistics under resampled assignments.",
    "coefficients": "Fitted response-model coefficients in design-matrix column order.",
    "theta": "Negative binomial dispersion parameter for the response.",
}

REMOVALS = {
    "n_umis": "Cells outside the response UMI range.",
    "n_responses": "Cells outside the range of detected response counts.",
    "p_mito": "Cells above the mitochondrial fraction limit.",
    "zero_twoplus_grnas": "Cells flagged for exclusion during guide assignment.",
    "user_specified": "Cells the user excluded.",
    "total": "Distinct cells excluded for any reason.",
}


def json_preview(path) -> str:
    """Display the original JSON verbatim and explain its fields outside the record."""
    source = path.read_text().strip()
    record = json.loads(source)
    fields = {}

    def describe(values, definitions):
        for name, value in values.items():
            fields[name] = definitions[name]
            if isinstance(value, dict):
                describe(value, REMOVALS if name == "cells_removed" else FIELDS)

    describe(record, FIELDS)
    return f"<pre>{html.escape(source)}</pre>" + nt.meanings(fields)


def table_leaf(definition) -> str:
    """The table's presence and its column requirements are independent."""
    path = ANALYSIS / (definition["name"] + ".parquet")
    frame = pq.read_table(path).to_pandas()
    # Strategy-dependent identifiers are required when the strategy uses them.
    optional = {c["name"] for c in definition["columns"] if not c["required"] and "present_under" not in c}
    if definition["extra_columns"] == "covariates":
        optional.update(set(frame.columns) - {"cell_id"})
    # Shorten lists for display only. Retain each list's actual length, including zero.
    for column in ("z_null", "coefficients"):
        if column in frame:
            frame[column] = frame[column].map(lambda values: f"{nt.cell(values)} ({nt.n(len(values), 'value')})")
    body = nt.rows(frame, index=False, optional=optional, results=path.name == "results.parquet")
    body += nt.meanings({name: FIELDS[name] for name in frame.columns})
    status = "Required" if definition["required"] else "Optional"
    return nt.leaf(path.name, definition["description"], status, body, 2)


def assignments_branch(path) -> str:
    data = ad.read_h5ad(path)
    return nt.branch(path.name, "Guide assignments and cells flagged for QC", "Required", [
        nt.leaf("X", "Guide calls for each cell", "Required",
                nt.matrix_preview(data.X, data.obs, data.var, guides=True, assignments=True), 3),
        nt.leaf("obs", "Which cells were flagged during assignment", "Required",
                nt.indexed_table(data.obs, nt.CELL_ID, FIELDS, {"assignment_flagged"}), 3),
        nt.leaf("var", "Guides in matrix column order", "Required",
                nt.indexed_table(data.var, nt.GUIDE_ID, {}), 3),
    ], 2)


def analysis_tree() -> str:
    """Show all saved stages and optional tables in the complete worked example."""
    says = table_spec["descriptions"]
    header = json_preview(ANALYSIS / "analysis.json")
    children = [nt.leaf("analysis.json", says["analysis.json"], "Required", header, 1)]
    for stage in table_spec["stages"]:
        folder = ANALYSIS / stage
        inside = []
        if stage in RECORDS:
            record = json_preview(folder / "record.json")
            inside.append(nt.leaf("record.json", RECORDS[stage], "Required", record, 2))
        if stage == "assign_grnas":
            inside.append(assignments_branch(folder / "assignments.h5ad"))
        inside.extend(table_leaf(t) for t in table_spec["tables"] if t["stage"] == stage)
        children.append(nt.branch(f"{stage}/", says["stages"][stage], "Required if completed", inside, 1))

    fits = next(t for t in table_spec["tables"] if t["name"] == table_spec["fits"]["table"])
    children.append(nt.branch("cache/", says["fits"], "Optional", [table_leaf(fits)], 1))
    return nt.as_tree("".join(children))
