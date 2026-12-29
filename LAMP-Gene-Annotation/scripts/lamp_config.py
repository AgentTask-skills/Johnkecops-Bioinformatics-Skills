"""Optional JSON overrides for the panel and the binding model.

Set LAMP_CONFIG to a JSON file and every key in it replaces the module
constant of the same name. Unknown keys are an error rather than a silent
no-op, because a typo in a threshold would otherwise change nothing and be
invisible in the output.
"""

import json
import os

# Every setting any module in this skill accepts. Validated as a whole so that
# a typo is caught even though each module applies only its own subset.
ALLOWED = {
    # panel construction (fetch_panel.py)
    "SPECIES_PANEL", "DETERMINANT_PANEL", "SPECIES_GENE", "DETERMINANT_TERM",
    "SPECIES_SLEN", "DETERMINANT_SLEN", "INCLUDE_SYNTHETIC", "MAX_RECORD_NT",
    "SPECIES_PANEL_TAXA", "DETERMINANT_PANEL_GENERA", "ORGANISM_ALIASES",
    "REFERENCES", "SPECIES_CDS_NT", "MIN_RECORD_FRACTION",
    # binding model (primer_specificity.py)
    "PRIMER_SETS", "MAX_MISMATCH", "THREE_PRIME_NT", "SPAN_MIN", "SPAN_MAX",
}


def apply(namespace, keys):
    """Override `keys` in `namespace` from $LAMP_CONFIG. Returns what changed."""
    path = os.environ.get("LAMP_CONFIG")
    if not path:
        return []
    with open(path) as fh:
        cfg = json.load(fh)
    unknown = sorted(set(cfg) - ALLOWED)
    if unknown:
        raise SystemExit(
            f"{path}: unknown setting(s) {unknown}; accepted settings are "
            f"{sorted(ALLOWED)}"
        )
    changed = []
    for key, value in cfg.items():
        if key not in keys:
            continue  # belongs to another module
        current = namespace.get(key)
        if isinstance(current, tuple) and isinstance(value, list):
            value = tuple(value)
        if isinstance(current, dict) and isinstance(value, dict):
            value = {
                k: tuple(v) if isinstance(v, list) else v for k, v in value.items()
            }
        namespace[key] = value
        changed.append(key)
    return changed
