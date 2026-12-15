"""Consistency checks across the workshop notebooks. Day 1 and Day 2 are the standard."""
import ast, builtins, json, re, sys, glob
from pathlib import Path

# display is IPython's, so a notebook has it without importing anything
BUILTIN = set(dir(builtins)) | {"__file__", "_", "get_ipython", "In", "Out", "exit", "quit", "display"}
problems = []
def bad(f, msg): problems.append(f"{f}: {msg}")

def code_of(cell):
    s = "".join(cell["source"])
    # drop IPython magics so the rest can be parsed as plain Python
    out = []
    for l in s.splitlines():
        if re.match(r"\s*[!%]", l):                       # !command / %magic
            out.append(re.match(r"\s*", l).group(0) + "pass")
        elif re.match(r"\s*\w+\s*=\s*[!%]", l):           # name = !command
            out.append(re.sub(r"=\s*[!%].*", "= []", l))
        else:
            out.append(l)
    return "\n".join(out)

class Defs(ast.NodeVisitor):
    """collect every name a cell binds"""
    def __init__(self): self.names = set()
    def visit_Name(self, n):
        if isinstance(n.ctx, (ast.Store, ast.Del)): self.names.add(n.id)
        self.generic_visit(n)
    def visit_alias(self, n): self.names.add((n.asname or n.name).split(".")[0])
    def visit_FunctionDef(self, n): self.names.add(n.name); self.generic_visit(n)
    def visit_AsyncFunctionDef(self, n): self.names.add(n.name); self.generic_visit(n)
    def visit_ClassDef(self, n): self.names.add(n.name); self.generic_visit(n)
    def visit_ExceptHandler(self, n):
        if n.name: self.names.add(n.name)
        self.generic_visit(n)
    def visit_arg(self, n): self.names.add(n.arg); self.generic_visit(n)

class Uses(ast.NodeVisitor):
    def __init__(self): self.names = []
    def visit_Name(self, n):
        if isinstance(n.ctx, ast.Load): self.names.append((n.id, n.lineno))

def check(f):
    nb = json.load(open(f))
    cells = nb["cells"]
    # --- notebook level
    ks = nb.get("metadata", {}).get("kernelspec", {})
    if ks.get("name") != "enzyme-design" or ks.get("display_name") != "Enzyme Design":
        bad(f, f"kernel is {ks.get('name')!r}/{ks.get('display_name')!r}, expected enzyme-design/Enzyme Design")
    known = set(); setup_done = False
    setup_i = next((j for j, c in enumerate(cells)
                    if c["cell_type"] == "code" and re.search(r"^WORK\s*=", "".join(c["source"]), re.M)), None)
    for i, c in enumerate(cells):
        s = "".join(c["source"])
        if c["cell_type"] == "code":
            if c.get("outputs"): bad(f, f"cell {i} still has outputs")
            if c.get("execution_count") is not None: bad(f, f"cell {i} has an execution count")
            src = code_of(c)
            try:
                tree = ast.parse(src)
            except SyntaxError as e:
                bad(f, f"cell {i} does not parse: {e}"); continue
            d = Defs(); d.visit(tree)
            u = Uses(); u.visit(tree)
            here = known | d.names | BUILTIN      # names this cell binds itself are fine
            # only on the solutions: blanking an exercise deliberately removes the
            # definitions the student is meant to write, so a student notebook
            # legitimately uses names no earlier cell defines
            if "_solutions" in f:
                for name, _ in u.names:
                    if name not in here:
                        bad(f, f"cell {i} uses {name!r}, which no earlier cell defines")
            known |= d.names
            # --- first code cell conventions (Day 1 is the standard)
            if i == setup_i and f.startswith("Day"):
                setup_done = True
                # the SHELL line is for the Marburg Jupyter only: UMR and the
                # shared Day 1 carry it, the cluster notebooks do not
                has_shell = 'os.environ["SHELL"] = "/bin/bash"' in s
                if "_MPI" in f and has_shell:
                    bad(f, "an MPI notebook sets SHELL; only UMR and Day 1 need that")
                if "_MPI" not in f and not has_shell:
                    bad(f, "the setup cell does not set SHELL")
                for line in s.splitlines():
                    if 'os.environ["SHELL"]' in line and line.strip() != 'os.environ["SHELL"] = "/bin/bash"':
                        bad(f, f"SHELL line is not the Day 1 one: {line!r}")

            if "# TODO" in s:
                for line in s.splitlines():
                    if line.strip().startswith("# TODO") and not line.strip().startswith("# TODO: "):
                        bad(f, f"cell {i}: TODO without a colon: {line.strip()!r}")
                if not s.startswith("# TODO: "):
                    bad(f, f"cell {i}: TODO is not the first line")
        if "MPLBACKEND" in s and re.search(r'MPLBACKEND"\] = "Agg"\s*#', s):
            bad(f, f"cell {i}: MPLBACKEND line still carries a comment")
    # --- UMR must not mention the cluster or cluster machinery
    if "_UMR" in f:
        for i, c in enumerate(cells):
            s = "".join(c["source"])
            for w in ("CONDA_EXE", "MPNN_ENV", "MPNN_DIR", "RFD3_ENV", "/opt/", "conda", "sbatch", "on the cluster", "the cluster", "RAVEN", "VIPER"):
                if w in s: bad(f, f"cell {i} mentions {w!r}")
    if "_MPI" in f:
        for i, c in enumerate(cells):
            s = "".join(c["source"])
            if 'os.environ["SHELL"]' in s and i != setup_i:
                bad(f, f"cell {i} sets SHELL outside the setup cell")
            # whole words only: Day 8's own run_boltz2 is not the cloud helper run_boltz
            if "workshop import" in s or re.search(r"\b(run_boltz|run_mpnn|run_rfd3|run_min_md)\b", s):
                bad(f, f"cell {i} uses a cloud helper in an MPI notebook")

for f in sorted(glob.glob("Day*.ipynb")) + ["Update_Workshop_Material.ipynb"]:
    check(f)
    if f.startswith("Day") and not Path(f).exists(): pass

# --- MPI and UMR must stay the same notebook: same headings, same exercises
for mpi in sorted(glob.glob("Day*_MPI_solutions.ipynb")):
    umr = mpi.replace("_MPI_", "_UMR_")
    if not Path(umr).exists(): bad(mpi, "no UMR version"); continue
    def heads(p): return [ "".join(c["source"]).strip() for c in json.load(open(p))["cells"]
                           if c["cell_type"] == "markdown" and "".join(c["source"]).lstrip().startswith("#")]
    def todos(p): return [ "".join(c["source"]).splitlines()[0] for c in json.load(open(p))["cells"]
                           if c["cell_type"] == "code" and "".join(c["source"]).startswith("# TODO")]
    ALLOWED = {
        ("## 2. Minimize and equilibrate", "## 2. Minimize, equilibrate and run"),
        ("### 2.2 Equilibrate", "### 2.2 How the equilibration went"),
        ("## 3. Run it", "## 3. The production run"),
        ("# TODO: how long will the production run take?", "# TODO: how long did the production run take?"),
    }
    MPI_ONLY = {"## -1. Install missing packages"}
    hm, hu = [h for h in heads(mpi) if h not in MPI_ONLY], heads(umr)
    if len(hm) != len(hu): bad(mpi, f"{len(hm)} headings vs {len(hu)} in UMR")
    else:
        for a, b in zip(hm, hu):
            if a != b and (a, b) not in ALLOWED: bad(mpi, f"heading differs: {a!r} vs {b!r}")
    tm, tu = todos(mpi), todos(umr)
    if len(tm) != len(tu):
        bad(mpi, f"{len(tm)} exercises vs {len(tu)} in UMR")
    else:
        for a, b in zip(tm, tu):
            if a != b and (a, b) not in ALLOWED: bad(mpi, f"exercise differs: {a!r} vs {b!r}")

missing = set()
for f in sorted(glob.glob("Day*.ipynb")):
    for c in json.load(open(f))["cells"]:
        if c["cell_type"] != "code": continue
        s_ = "".join(c["source"])
        for m in re.finditer(r'INPUT\s*/\s*"([^"]+)"(?:\s*/\s*"([^"]+)")?', s_):
            p_ = Path("Input_Files") / m.group(1) / (m.group(2) or "")
            if not p_.exists(): missing.add((f, str(p_)))
for f, p_ in sorted(missing): print(f"MISSING INPUT: {p_}  (used by {f})")

print("\n".join(problems) if problems else "no problems found")
print(f"\n{len(problems)} problems")
