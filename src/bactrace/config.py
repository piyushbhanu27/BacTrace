"""Configuration: packaged defaults, deep-merged user overrides, canonical hash."""
import copy
import hashlib
import json
from importlib import resources

from .errors import ConfigError


# The only keys accepted without being a known setting: free-text documentation keys. Any other unknown key,
# including one that starts with an underscore (e.g. a mistyped '_q_precursor_max'), is rejected.
DOC_KEYS = ("_doc", "_comment")


def default_config():
    return json.loads(resources.files("bactrace").joinpath("data", "default_config.json").read_text())


def _merge(base, over, path=""):
    if not isinstance(over, dict):
        raise ConfigError(f"configuration {('section ' + repr(path[:-1])) if path else 'file'} must be a JSON object")
    for k, v in over.items():
        if k not in base and k not in DOC_KEYS:
            raise ConfigError(f"unknown configuration key '{path}{k}'")
        if isinstance(base.get(k), dict):
            if not isinstance(v, dict):
                raise ConfigError(f"configuration key '{path}{k}' must be a JSON object, got {type(v).__name__}")
            _merge(base[k], v, path + k + ".")
        else:
            base[k] = v
    return base


def load_config(path=None):
    cfg = default_config()
    if path:
        try:
            with open(path) as fh:
                user = json.load(fh)
        except json.JSONDecodeError as e:
            raise ConfigError(f"{path}: not valid JSON ({e})")
        cfg = _merge(copy.deepcopy(cfg), user)
    try:
        validate_config(cfg)
    except ConfigError:   # ConfigError subclasses ValueError: pass its message through unchanged
        raise
    except (TypeError, ValueError, KeyError, AttributeError) as e:   # mistyped values: one-line error, not a traceback
        raise ConfigError(f"invalid configuration value ({type(e).__name__}: {e})")
    return cfg


def _is_number(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def validate_config(cfg):
    for k in ("exclude_decoys",):
        if not isinstance(cfg["filters"][k], bool):
            raise ConfigError(f"filters.{k} must be true or false")
    for k in ("q_precursor_max", "q_precursor_global_max", "q_pg_run_max", "q_pg_global_max"):
        v = cfg["filters"][k]
        if v is not None and not _is_number(v):
            raise ConfigError(f"filters.{k} must be null or a number within [0, 1]")
    sc = cfg["specificity"]
    for k in ("il_equivalent", "one_substitution_screen", "one_substitution_blocks_support"):
        if not isinstance(sc[k], bool):
            raise ConfigError(f"specificity.{k} must be true or false")
    for k in ("min_supporting_peptides_multi", "min_genus_specific_peptides_resolved"):
        if not (isinstance(sc[k], int) and not isinstance(sc[k], bool) and sc[k] >= 1):
            raise ConfigError(f"specificity.{k} must be an integer >= 1")
    st = cfg["stats"]
    if not (isinstance(st["min_detected_per_group"], int) and not isinstance(st["min_detected_per_group"], bool)):
        raise ConfigError("stats.min_detected_per_group must be an integer")
    if not (_is_number(st["ci_level"]) and 0 < st["ci_level"] < 1):
        raise ConfigError("stats.ci_level must be a number within (0, 1)")
    if not isinstance(st["covariates"], list):
        raise ConfigError("stats.covariates must be a list")
    e = cfg["entrapment"]
    if cfg["config_version"] != 2:
        raise ConfigError("configuration version 2 required; remove historical estimator settings")
    if not isinstance(e["levels"], list) or not e["levels"] or len(set(e["levels"])) != len(e["levels"]):
        raise ConfigError("entrapment.levels must be a nonempty list of distinct levels")
    for lv in e["levels"]:
        if lv not in ("precursor_run", "precursor", "peptide", "protein_group"):
            raise ConfigError(f"entrapment.levels: unknown level {lv}")
    for k in ("q_precursor_max", "q_precursor_global_max", "q_pg_run_max", "q_pg_global_max"):
        v = cfg["filters"][k]
        if v is not None and not (0 <= v <= 1):
            raise ConfigError(f"filters.{k} must be null or within [0, 1]")
    if cfg["stats"].get("signal_quantity_level", "precursor") not in ("precursor", "protein_group"):
        raise ConfigError("stats.signal_quantity_level must be 'precursor' or 'protein_group'")
    if cfg["stats"].get("depth_measure", "n_precursors") not in ("n_precursors", "n_protein_groups"):
        raise ConfigError("stats.depth_measure must be 'n_precursors' or 'n_protein_groups'")
    if cfg["reference"]["digestion"]["rule"] not in ("K*,R*", "trypsin/P"):
        raise ConfigError("reference.digestion.rule must be 'K*,R*' or 'trypsin/P'")
    _validate_remaining(cfg)


def _is_int(v):
    return isinstance(v, int) and not isinstance(v, bool)


def _validate_remaining(cfg):
    """Settings that were previously used unchecked: a mistyped value must be a configuration error (exit code 2),
    not a traceback or a silently different analysis."""
    import re
    ref = cfg["reference"]
    rules = ref["header_role_rules"]
    if not isinstance(rules, list):
        raise ConfigError("reference.header_role_rules must be a list of {pattern, role} objects")
    for i, r in enumerate(rules):
        if not isinstance(r, dict) or not isinstance(r.get("pattern"), str) or "role" not in r:
            raise ConfigError(f"reference.header_role_rules[{i}] must be an object with a string 'pattern' and a 'role'")
        if r["role"] not in ("human", "bacterial", "contaminant", "entrapment"):
            raise ConfigError(f"reference.header_role_rules[{i}].role must be one of human, bacterial, contaminant, entrapment")
        try:
            re.compile(r["pattern"])
        except re.error as e:
            raise ConfigError(f"reference.header_role_rules[{i}].pattern is not a valid regular expression ({e})")
    if not isinstance(ref.get("strict_fasta", False), bool):
        raise ConfigError("reference.strict_fasta must be true or false")
    dg = ref["digestion"]
    if not (_is_int(dg["missed_cleavages"]) and dg["missed_cleavages"] >= 0):
        raise ConfigError("reference.digestion.missed_cleavages must be an integer >= 0")
    for k in ("min_length", "max_length"):
        if not (_is_int(dg[k]) and dg[k] >= 1):
            raise ConfigError(f"reference.digestion.{k} must be an integer >= 1")
    if dg["min_length"] > dg["max_length"]:
        raise ConfigError("reference.digestion.min_length must not exceed max_length")
    if not isinstance(cfg["contamination"].get("apply_all_synonyms", False), bool):
        raise ConfigError("contamination.apply_all_synonyms must be true or false")
    st = cfg["stats"]
    if not isinstance(st.get("enabled", True), bool):
        raise ConfigError("stats.enabled must be true or false")
    if not _is_int(st["seed"]):
        raise ConfigError("stats.seed must be an integer")
    if not (isinstance(st["group_column"], str) and st["group_column"]):
        raise ConfigError("stats.group_column must be a non-empty string")
    c = st["contrasts"]
    if c != "all_pairs":
        if not isinstance(c, list):
            raise ConfigError("stats.contrasts must be 'all_pairs' or a list of {name, case: [...], control: [...]} objects")
        for i, x in enumerate(c):
            if not (isinstance(x, dict) and isinstance(x.get("name"), str) and isinstance(x.get("case"), list)
                    and isinstance(x.get("control"), list) and x["case"] and x["control"]):
                raise ConfigError(f"stats.contrasts[{i}] must be an object with a string 'name' and non-empty lists "
                                  "'case' and 'control'")
    if not isinstance(cfg["report"]["title"], str):
        raise ConfigError("report.title must be a string")


def canonical_json(cfg):
    return json.dumps(cfg, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def config_hash(cfg):
    return hashlib.sha256(canonical_json(cfg).encode()).hexdigest()
