"""Where s01 gets its sequences from.

Two backends behind one interface, because the same code has to run in two
places that allow different things.

`http` is the real one: plain REST against rest.ensembl.org and
rest.uniprot.org. It is the default, it is what runs on a laptop or a cluster,
and it is the only one that works outside a Claude session.

`skill` exists because some sandboxes refuse hand-written requests to those
hosts while permitting the ones a plugin declares. It routes the same four
lookups through the sci-bio-gene-protein-lookup plugin, when that plugin is
present. It is a convenience for developing the pipeline inside such a session,
not part of the method: both backends return the same records, and s01 cannot
tell which one it used.

The plugin's directory is found at run time rather than written down, because
its path contains account identifiers that have no business in a repository.
`auto` prefers http and falls back to skill, so a checkout with no plugin
behaves exactly as if this module did not exist.
"""
from __future__ import annotations
import glob
import os
import pathlib

ENS = "https://rest.ensembl.org"
UNI = "https://rest.uniprot.org/uniprotkb"
AFDB = "https://alphafold.ebi.ac.uk"


class HttpFetcher:
    """Plain REST. The reference implementation."""

    name = "http"

    def __init__(self, get, ensembl_host: str | None = None):
        self._get = get
        # rest.ensembl.org is the rolling endpoint: its ortholog sets change
        # with each quarterly Ensembl release. Pass a dated archive host
        # (config `ensembl_host`) to pin the release. See README.
        self.ens = (ensembl_host or ENS).rstrip("/")

    def orthologs(self, species: str, gene_id: str) -> list[dict]:
        d = self._get(f"{self.ens}/homology/id/{species}/{gene_id}"
                      f"?type=orthologues;format=condensed", "ensembl")
        return [{"species": h["species"], "gene_id": h["id"],
                 "protein_id": h["protein_id"], "type": h["type"]}
                for h in d["data"][0]["homologies"]]

    def protein_seq(self, protein_id: str) -> str:
        fa = self._get(f"{self.ens}/sequence/id/{protein_id}?type=protein",
                       "ensembl", accept="text/x-fasta")
        return "".join(fa.splitlines()[1:])

    def uniprot_seq(self, acc: str) -> str:
        fa = self._get(f"{UNI}/{acc}.fasta", "uniprot", accept="text/plain")
        return "".join(fa.splitlines()[1:])

    def uniprot_txt(self, acc: str) -> str:
        return self._get(f"{UNI}/{acc}.txt", "uniprot", accept="text/plain")

    def uniprot_xref(self, protein_id: str):
        """The UniProt accession Ensembl cross-references, reviewed first."""
        for db in ("Uniprot/SWISSPROT", "Uniprot/SPTREMBL"):
            d = self._get(f"{self.ens}/xrefs/id/{protein_id}?external_db={db}", "ensembl")
            if d:
                return d[0]["primary_id"]
        return None

    def alphafold_cif(self, acc: str, dest: pathlib.Path):
        """AlphaFold DB model as mmCIF, or None where there is no model."""
        meta = self._get(f"{AFDB}/api/prediction/{acc}", "afdb")
        if not meta:
            return None
        url = meta[0].get("cifUrl")
        if not url:
            return None
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(self._get(url, "afdb", accept="text/plain"))
        return dest


class SkillFetcher:
    """The same four lookups through the gene/protein lookup plugin."""

    name = "skill"

    def __init__(self, kernel_path: str):
        # The kernel reads SKILL_DIR out of the namespace it is exec'd into.
        ns: dict = {"SKILL_DIR": str(pathlib.Path(kernel_path).parent)}
        exec(compile(pathlib.Path(kernel_path).read_text(), kernel_path, "exec"), ns)
        missing = [n for n in ("ensembl_homology", "ensembl_sequence",
                               "get_uniprot_entries") if n not in ns]
        if missing:
            raise RuntimeError(f"plugin kernel lacks {', '.join(missing)}")
        self._ns = ns

    def orthologs(self, species: str, gene_id: str) -> list[dict]:
        d = self._ns["ensembl_homology"](gene_id=gene_id, species=species,
                                         homology_type="orthologues",
                                         max_homologies=1000)
        if d.get("homologies_truncated"):
            raise RuntimeError("ortholog list truncated; raise max_homologies")
        return [{"species": h["species"], "gene_id": h["id"],
                 "protein_id": h["protein_id"], "type": h["type"]}
                for h in d["homologies"]]

    def protein_seq(self, protein_id: str) -> str:
        d = self._ns["ensembl_sequence"](stable_id=protein_id, seq_type="protein")
        if not d.get("found"):
            raise RuntimeError(f"Ensembl has no protein {protein_id}")
        return d["seq"]

    def _uniprot(self, acc: str, fmt: str) -> str:
        d = self._ns["get_uniprot_entries"]([acc], format=fmt)
        if acc in (d.get("missing") or []) or acc not in d["records"]:
            raise RuntimeError(f"UniProt has no entry {acc}")
        return d["records"][acc]

    def uniprot_seq(self, acc: str) -> str:
        return "".join(self._uniprot(acc, "fasta").splitlines()[1:])

    def uniprot_txt(self, acc: str) -> str:
        return self._uniprot(acc, "txt")

    def uniprot_xref(self, protein_id: str):
        for db in ("Uniprot/SWISSPROT", "Uniprot/SPTREMBL"):
            d = self._ns["ensembl_xrefs"](protein_id, external_db=db)
            if d.get("xrefs"):
                return d["xrefs"][0]["primary_id"]
        return None

    def alphafold_cif(self, acc: str, dest: pathlib.Path):
        ns = self._structure_ns()
        if ns is None:
            raise RuntimeError("the protein-structure plugin is not here; "
                               "use --fetcher http for AlphaFold models")
        import os
        cwd = os.getcwd()
        dest.parent.mkdir(parents=True, exist_ok=True)
        try:                       # the call writes to ./alphafold/<acc>.cif
            os.chdir(dest.parent.parent)
            d = ns["alphafold_download_model"](acc, fmt="cif")
        finally:
            os.chdir(cwd)
        if not d.get("has_model"):
            return None
        src = pathlib.Path(d["path"])
        if src.resolve() != dest.resolve():
            dest.write_text(src.read_text())
        return dest

    def _structure_ns(self):
        if getattr(self, "_struct", "unset") != "unset":
            return self._struct
        k = _plugin_kernel("sci-biochem-protein-structure")
        if k is None:
            self._struct = None
        else:
            ns = {"SKILL_DIR": str(pathlib.Path(k).parent)}
            exec(compile(pathlib.Path(k).read_text(), k, "exec"), ns)
            self._struct = ns
        return self._struct


def _plugin_kernel(plugin: str = "sci-bio-gene-protein-lookup") -> str | None:
    """A plugin's kernel.py, or None. Never a path written into the repo.

    Two roots are searched because they hold different things: CS_PLUGINS points
    at a per-edition directory that may carry only the compute plugin, while the
    rest live under ~/.claude/plugins/synced/<id>/. A plugin directory may also
    carry a generation suffix (`~g2`), so both spellings are tried.
    """
    override = os.environ.get("IDR_LOOKUP_KERNEL" if plugin.startswith("sci-bio-gene")
                              else "IDR_STRUCTURE_KERNEL")
    if override:
        return override if os.path.isfile(override) else None

    roots = []
    if os.environ.get("CS_PLUGINS"):
        roots.append(os.environ["CS_PLUGINS"])
    # $HOME is not the account's home inside a sandboxed cell -- it is redirected
    # into the work folder -- so the passwd entry is checked as well.
    homes = [os.environ.get("HOME")]
    try:
        import pwd
        homes.append(pwd.getpwuid(os.getuid()).pw_dir)
    except Exception:
        pass
    for h in dict.fromkeys(x for x in homes if x):
        roots.append(str(pathlib.Path(h) / ".claude" / "plugins" / "synced" / "*"))

    hits = [
        f for root in roots for pat in ("", "~g*")
        for f in glob.glob(f"{root}/{plugin}{pat}/skills/{plugin}/kernel.py")
        if os.path.isfile(f) and os.access(f, os.R_OK)
    ]
    return max(hits, key=os.path.getctime) if hits else None


def make_fetcher(mode: str, get, ensembl_host: str | None = None):
    """mode: http (default), skill, or auto (http, falling back to skill).

    ensembl_host pins the Ensembl release; None means the rolling endpoint.
    """
    if mode == "http":
        return HttpFetcher(get, ensembl_host)
    kernel = _plugin_kernel()
    if mode == "skill":
        if not kernel:
            raise SystemExit(
                "--fetcher skill: the sci-bio-gene-protein-lookup plugin is not "
                "here. Use --fetcher http, which is what runs outside a Claude "
                "session anyway.")
        return SkillFetcher(kernel)
    if mode != "auto":
        raise SystemExit(f"--fetcher must be http, skill or auto, not {mode!r}")
    try:
        import urllib.request
        host = (ensembl_host or ENS).rstrip("/")
        urllib.request.urlopen(host + "/info/ping?content-type=application/json",
                               timeout=15).read()
        return HttpFetcher(get, ensembl_host)
    except Exception as e:
        if not kernel:
            raise SystemExit(f"Ensembl is not reachable ({type(e).__name__}) and "
                             f"the lookup plugin is not here.")
        print(f"  Ensembl not reachable directly ({type(e).__name__}); "
              f"using the lookup plugin")
        return SkillFetcher(kernel)
