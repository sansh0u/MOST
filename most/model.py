from pathlib import Path
from typing import Optional
from importlib.resources import files
from pydantic import BaseModel, Field, field_validator, model_validator

DEFAULTS = {
    "project": "Project",
    "threads": 16,
    "primer": "CAAGCGTTGGCTTCTCGCATCT",
    "linker1": "GTGGCCGATGTTTCGCATCGGCGTACGACT",
    "linker2": "ATCCACGTGCTTGAGAGGCCAGAGCATTCG",
    "barcode_file": str(files("most.barcode") / "20240614_2500barcode_AB_update.txt"),
    "rna_barcode_file": str(files("most.barcode") / "20240614_2500barcode_AB_update_RNA.txt"),
    "umi_len": 10,
    "hdist": 3,
    "rna_lib": "illumina",
    "adapter": "AAGCAGTGGTATCAACGCAGAGTGAATGGG",
    "adapter_mismatch": 1,
}


def empty_to_default(v, key):
    if key not in DEFAULTS:
        return v
    if v is None or (isinstance(v, str) and v.strip() == ""):
        return DEFAULTS[key]
    return v


class SequenceFile(BaseModel):
    model_config = {"extra": "forbid"}
    file1: str
    file2: str


class Reference(BaseModel):
    model_config = {"extra": "forbid"}
    genome: str
    chromap_index: Optional[str] = None
    fa_file: str
    gtf_file: str
    star_index: str
    barcode_file: Optional[str] = None

    @field_validator("barcode_file", mode="before")
    @classmethod
    def replace_defaults(cls, v):
        return v

    @field_validator("genome", mode="before")
    @classmethod
    def check_genome(cls, v):
        if v is None:
            raise ValueError("reference.genome is required")
        if isinstance(v, str):
            v = v.strip()
            if not v:
                raise ValueError("reference.genome cannot be empty")
        return v


STAR_DEFAULTS = {
    "outFilterScoreMinOverLread": "0.3",
    "outFilterMatchNminOverLread": "0.3",
    "alignIntronMin": "20",
    "alignIntronMax": "1000000",
}


def parse_star_params(value):
    """Normalize YAML keys or a pasted STAR argument string to option/value pairs."""
    import re

    if value is None or value == "":
        return {}
    if isinstance(value, str):
        pairs = []
        for word in value.split():
            if word.startswith("--"):
                pairs.append((word, []))
            elif pairs:
                pairs[-1][1].append(word)
            else:
                raise ValueError("STAR parameter strings must start with --name")
    elif isinstance(value, dict):
        pairs = value.items()
    else:
        raise ValueError("star_params expects a mapping or --name value string")

    result = {}
    for key, raw in pairs:
        name = str(key).removeprefix("--")
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", name) or name in result:
            raise ValueError(f"Invalid or repeated STAR parameter: {key}")
        parts = raw if isinstance(raw, list) else [raw]
        words = []
        for part in parts:
            if isinstance(part, bool) or not isinstance(part, (str, int, float)):
                raise ValueError(f"Invalid value for --{name}. Quote yes/no strings.")
            words.extend(str(part).split())
        if not words or any(w.startswith("--") or not re.fullmatch(r"[A-Za-z0-9_.,+:/=@%-]+", w) for w in words):
            raise ValueError(f"Missing or unsupported value for --{name}")
        result[name] = " ".join(words)
    return result


class Advanced(BaseModel):
    model_config = {"extra": "forbid"}
    primer: str = DEFAULTS["primer"]
    linker1: str = DEFAULTS["linker1"]
    linker2: str = DEFAULTS["linker2"]
    umi: Optional[str] = None
    umi_len: int = DEFAULTS["umi_len"]
    bc: Optional[str] = None
    hdist: int = DEFAULTS["hdist"]
    rna_lib: str = DEFAULTS["rna_lib"]
    adapter: str = DEFAULTS["adapter"]
    adapter_mismatch: int = DEFAULTS["adapter_mismatch"]

    star_params: dict[str, str] = Field(default_factory=dict)

    @field_validator("star_params", mode="before")
    @classmethod
    def validate_star_params(cls, value):
        return parse_star_params(value)

    @model_validator(mode="before")
    @classmethod
    def normalize_keys(cls, data):
        if isinstance(data, dict):
            data = {str(k).lower(): v for k, v in data.items()}
            if "additional_star_params" in data:
                if "star_params" in data:
                    raise ValueError("Use only one of star_params and additional_STAR_params")
                data["star_params"] = data.pop("additional_star_params")
            if data.get("umi_len") is None or str(data["umi_len"]).strip() == "":
                data.pop("umi_len", None)
        return data

    @field_validator("*", mode="before")
    @classmethod
    def replace_defaults(cls, v, info):
        return empty_to_default(v, info.field_name)

    @field_validator("umi_len")
    @classmethod
    def check_umi_len(cls, v):
        if v < 0:
            raise ValueError("umi_len must be >= 0")
        return v


class Runtime(BaseModel):
    k1: Optional[int] = None
    k2: Optional[int] = None
    bc2_start: Optional[int] = None
    bc2_end: Optional[int] = None
    bc1_start: Optional[int] = None
    bc1_end: Optional[int] = None
    restrictleft1: Optional[int] = None
    restrictleft2: Optional[int] = None
    seq_start: Optional[int] = None
    chromap_min_read_length: Optional[int] = None
    umi_start: Optional[int] = None


class Config(BaseModel):
    model_config = {"extra": "forbid"}
    project: str = DEFAULTS["project"]
    method: str
    sequence_file: SequenceFile
    reference: Reference
    out_dir: Optional[str] = None
    threads: int = DEFAULTS["threads"]
    advanced: Advanced = Field(default_factory=Advanced)
    runtime: Runtime = Field(default_factory=Runtime)
    tools: dict = Field(default_factory=dict)

    @field_validator("project", "threads", mode="before")
    @classmethod
    def replace_defaults(cls, v, info):
        return empty_to_default(v, info.field_name)

    @field_validator("out_dir", mode="before")
    @classmethod
    def default_outdir(cls, v, info):
        if v is not None and isinstance(v, str) and v.strip():
            return v
        data = info.data
        if "sequence_file" not in data:
            return "output"
        return str(Path(data["sequence_file"].file1).parent / "output")

    @field_validator("method", mode="before")
    @classmethod
    def normalize_method(cls, v):
        if v is None:
            raise ValueError("method is required")
        v = v.upper()
        if v not in {"RNA", "ATAC", "ZUMIS", "ASTRO", "DMT"}:
            raise ValueError(f"Unknown method: {v}")
        return v

    @field_validator("threads")
    @classmethod
    def check_threads(cls, v):
        return DEFAULTS["threads"] if v <= 0 else v

    @model_validator(mode="after")
    def set_atac_umi_default(self):
        adv = self.advanced
        if self.method == "ATAC" and "umi_len" not in adv.model_fields_set and not adv.umi:
            adv.umi_len = 0
        return self

    @model_validator(mode="after")
    def check_tools(self):
        if not self.reference.barcode_file:
            self.reference.barcode_file = (
                DEFAULTS["rna_barcode_file"]
                if self.method == "RNA"
                else DEFAULTS["barcode_file"]
            )
        if self.method == "ZUMIS" and not self.tools.get("zumis"):
            raise ValueError("method=ZUMIS requires tools.zUMIs configuration")
        if self.method == "ASTRO" and not self.tools.get("astro"):
            raise ValueError("method=ASTRO requires tools.ASTRO configuration")
        return self