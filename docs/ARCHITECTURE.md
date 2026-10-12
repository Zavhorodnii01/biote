# Pipeline Architecture

How a FASTA file becomes a pathogenicity report, and why the code is shaped the way it is.

## C4 Level 2 — Containers

```mermaid
graph LR
    User([Clinician / Student])
    subgraph App["Nanopore Pathogenicity Pipeline"]
        API["FastAPI<br/>api/endpoints.py"]
        CLI["Scripts<br/>run_comparison.py, demo.py"]
        Runner["PipelineRunner<br/>step chain"]
        DB[("SQLite<br/>samples, hits, results")]
        Files["HTML + JSON<br/>data/results/"]
    end
    BLAST["BLAST+ / DIAMOND"]
    ASM["Flye / Unicycler"]
    VFDB[("VFDB")]
    CARD[("CARD")]

    User --> API
    User --> CLI
    API --> Runner
    CLI --> Runner
    Runner --> DB
    Runner --> Files
    Runner --> BLAST
    Runner --> ASM
    BLAST --> VFDB
    BLAST --> CARD
```

## C4 Level 3 — Inside PipelineRunner

The runner owns the services and executes an ordered list of steps. Each step
reads and writes one shared `PipelineContext`.

```mermaid
graph TD
    Config["PipelineConfig<br/>(frozen: input, stop_after, assembler, alignment)"]
    Runner["PipelineRunner.run(config)"]
    Ctx["PipelineContext<br/>(data carried between steps)"]

    S1["1 ReadStatsStep<br/>N50, GC%, counts"]
    S2["2 AssemblyStep<br/>reads → contigs (optional)"]
    S3["3 RegisterSampleStep<br/>persist metadata"]
    S4A["4 AlignmentStep(VIRULENCE)<br/>vs VFDB"]
    S4B["4 AlignmentStep(RESISTANCE)<br/>vs CARD"]
    S5["5 ClassificationStep<br/>TPM + risk level"]
    S6["6 ReportingStep<br/>Plotly HTML + JSON"]
    Result["PipelineResult"]

    Config --> Runner
    Runner --> S1 --> S2 --> S3 --> S4A --> S4B --> S5 --> S6 --> Result
    S1 -.-> Ctx
    S2 -.-> Ctx
    S3 -.-> Ctx
    S4A -.-> Ctx
    S4B -.-> Ctx
    S5 -.-> Ctx
    S6 -.-> Ctx

    DBH["Database<br/>(one engine)"]
    DBH --> S3
    DBH --> S4A
    DBH --> S4B
    DBH --> S5
```

`stop_after` cuts the chain: any step whose `Stage` is greater than
`config.stop_after` does not execute.

```python
from nanopore_pipeline.pipeline.config import PipelineConfig, Stage

runner.run(PipelineConfig("s1", Path("reads.fasta")))                          # full run
runner.run(PipelineConfig("s1", Path("reads.fasta"), stop_after=Stage.REGISTER))  # QC + register only
runner.run(PipelineConfig("s1", Path("reads.fasta"), assembler="unicycler"))   # assemble first
```

## File map

| File | Responsibility |
|---|---|
| `pipeline/config.py` | `PipelineConfig` (immutable run description) + `Stage` enum |
| `pipeline/context.py` | `PipelineContext` — data passed between steps |
| `pipeline/steps.py` | `PipelineStep` contract + all six steps, in execution order |
| `pipeline_runner.py` | Wires services, builds the chain, executes it |
| `db/session.py` | `Database` — the single engine + session factory |
| `models/pipeline_result.py` | `PipelineResult` returned to callers |

---

## ADR-001 — Step chain instead of a monolithic `run()`

**Context.** `run()` was ~200 lines of procedural code with inlined assembly
fallback logic and two near-identical alignment blocks. A new step (e.g. gene
calling with Prodigal, still on the thesis TODO) meant editing that function,
and no step could be tested in isolation.

**Options.** (a) Keep the monolith and extract private helpers. (b) Pipes-and-filters:
a list of step components over a shared context. (c) A full DAG/workflow engine
(Snakemake, Nextflow).

**Decision.** (b). It gives testable components and an obvious insertion point for
new steps, without the operational weight of (c), which is disproportionate for a
single-machine thesis pipeline.

**Consequences.** Adding a step = one class + one list entry. Each step is unit-testable.
Cost: one extra indirection to read through. Two files instead of one.

## ADR-002 — One shared `Database` engine instead of a `db_url` per component

**Context.** `DatabaseManager`, `AlignmentWrapper` and `PathogenicityClassifier`
each took a `db_url` string and each called `get_session_factory(url)`, which
calls `create_engine()`. Three engines and three connection pools against the
same SQLite file.

**Options.** (a) Leave it. (b) Cache engines by URL with `lru_cache`. (c) A `Database`
object created once and injected into all three.

**Decision.** (c). It fixes the duplication and makes the dependency explicit at the
constructor, which (b) hides behind a global cache.

**Consequences.** One engine per run, and one per server process — the API's lazy
singletons in `api/endpoints.py` share a single `Database` rather than building one
each. Constructors accept `Database | str`, so existing `PipelineRunner(db_url)` calls
still work. `expire_on_commit=False` is retained — several methods return ORM objects
after closing their session and callers read attributes off the detached instance.
Note: because `Database.__init__` runs `create_all`, constructing `AlignmentWrapper`
or `PathogenicityClassifier` against a nonexistent SQLite path now creates the file
and schema instead of failing at first query. Idempotent, but a behaviour change.

## ADR-003 — `PipelineConfig` object instead of 12 keyword arguments

**Context.** `run()` took 12 parameters. Callers passed different subsets, and
`perform_assembly=True, assembler="none"` was a representable but meaningless state.

**Options.** (a) Keep the keyword arguments. (b) A frozen `PipelineConfig` dataclass.

**Decision.** (b), with `perform_assembly` + `assembler` collapsed into a single
`assembler` field where `"none"` means skip, and `skip_vf`/`skip_amr` inverted to
positive `align_virulence`/`align_resistance`. Values are validated in `__post_init__`.

**Consequences.** Invalid combinations are unrepresentable and bad values fail fast
at construction. Breaking change for the 7 in-repo `run()` call sites, all updated.
The REST API keeps its original query-parameter names (`skip_vf`, `perform_assembly`)
and translates them, so the HTTP contract is unchanged.
