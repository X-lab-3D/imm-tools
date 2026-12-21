"""Tests of the public Python interface (import immtools)."""
from pathlib import Path

import pytest

import immtools

DATA = Path(__file__).parent / "data"
HLA_A2 = ("GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLGTLRGYYN"
          "QSEAGSHTVQRMYGCDVGSDWRFLRGYHQYAYDGKDYIALKEDLRSWTAADMAAQTTKHKWEAAHVAEQLRAYLEGTCVEWL"
          "RRYLENGK")
TRB = ("DAGVIQSPRHEVTEMGQEVTLRCKPISGHNSLFWYRQTMMRGLELLIYFNNNVPIDDSGMPEDRFSAKMPNASFSTLKIQPSEPR"
       "DSAVYFCASSYVGNTGELFFGEGSRLTVLEDLKNVFPPEVAVFEPSEAEISHTQKATLVCLATGFYPDHVELSWWVNGKEVHSG"
       "VSTDPQPLKEQPALNDSRYALSSRLRVSATFWQNPRNHFRCQVQFYGLSENDEWTQDRAKPVTQIVSAEAWGRAD")


def test_number_mhc():
    n = immtools.number_mhc(HLA_A2)
    assert n.chain_type == "MHC_I"
    assert n.labels[:3] == ["1", "2", "3"] and dict(zip(n.labels, n.sequence))["1011"] == "C"
    assert [d[0] for d in n.domains] == ["G_ALPHA1", "G_ALPHA2"]
    with pytest.raises(ValueError):
        immtools.number_mhc("ACDEFGHIKL" * 10)


def test_number_tcr():
    n = immtools.number_tcr(TRB, constant=True)
    lab = dict(zip(n.labels, n.sequence))
    assert n.chain_type == "TCR_beta" and n.genes["v_gene"].startswith("TRBV")
    assert lab["23"] == lab["104"] == lab["1023"] == lab["1104"] == "C"
    with pytest.raises(ValueError):
        immtools.number_tcr(HLA_A2)


def test_structure_functions(tmp_path):
    pdb = DATA / "3qdg_rcsb.pdb"
    rows = immtools.annotate(pdb)
    assert [r["type"] for r in rows] == ["MHC_I", "B2M", "peptide", "TCR_alpha", "TCR_beta"]
    assert rows[0]["gene_allele"].startswith("HLA-A*02:01")
    assert immtools.complexes(DATA / "1d9k_two_copies.pdb")[1] == \
        {"mhc": "G", "mhcb": "H", "pep": "Q", "tcra": "E", "tcrb": "F"}
    cdr3 = {c["chain"]: c["sequence"] for c in immtools.cdrs(pdb) if c["cdr"] == "CDR3"}
    assert set(cdr3) == {"D", "E"}
    out = tmp_path / "x.cif"
    text = immtools.renumber(DATA / "3qdg_rcsb.cif", out=out, constant=True)
    assert text.startswith("data_") and out.read_text() == text
    assert {r["status"] for r in immtools.check(text) if r["check"] == "numbering"} == {"OK"}
    std = immtools.rechain(immtools.select_complex(DATA / "1d9k_two_copies.pdb", 2))
    assert [c["chain"] for c in immtools.annotate(std)] == ["A", "B", "M", "N", "P"]
    with pytest.raises(ValueError):
        immtools.rechain(DATA / "1d9k_two_copies.pdb")       # two complexes
    with open(pdb) as fh:                                    # open files work too
        assert len(immtools.annotate(fh)) == 5
    model = immtools.structure(text)                         # Biopython model of the result
    assert model["D"][104].get_resname() == "CYS"
    assert model["A"][2023].get_resname() == "CYS"


def test_examples(tmp_path):
    """The example scripts run on the test structures."""
    import subprocess
    import sys
    ex = Path(__file__).parents[1] / "examples"
    r = subprocess.run([sys.executable, ex / "cdr3_table.py", DATA / "1mi5_tcr_pmhc.pdb"],
                       capture_output=True, text=True, check=True)
    rows = [l.split("\t") for l in r.stdout.splitlines()]
    assert rows[1][5] == "ILPLAGGTSYGKLT" and "112A" in rows[1][7].split(",")
    imgt = tmp_path / "3qdg_imgt.pdb"
    immtools.renumber(DATA / "3qdg_rcsb.pdb", out=imgt)
    r = subprocess.run([sys.executable, ex / "pymol_regions.py", "-footprint", imgt],
                       capture_output=True, text=True, check=True)
    assert "select cdr3b, 3qdg_imgt and chain E and resi 105+106" in r.stdout
    assert "python end" in r.stdout


def test_docking_rmsd(tmp_path):
    """A model with other chain IDs and numbering scores perfectly against its reference."""
    import subprocess
    import sys
    model = []
    rename = {"A": "Q", "B": "R", "C": "S", "D": "T", "E": "U"}
    for line in (DATA / "3qdg_rcsb.pdb").read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[21] in rename:
            line = f"{line[:21]}{rename[line[21]]}{int(line[22:26]) + 300:4d}{line[26:]}"
        if line.startswith(("ATOM", "HETATM", "TER", "END")):
            model.append(line)
    m = tmp_path / "model.pdb"
    m.write_text("\n".join(model) + "\n")
    ex = Path(__file__).parents[1] / "examples" / "docking_rmsd.py"
    r = subprocess.run([sys.executable, ex, DATA / "3qdg_rcsb.pdb", m],
                       capture_output=True, text=True, check=True)
    row = r.stdout.splitlines()[1].split("\t")
    assert row[1:5] == ["0.00", "0.00", "1.00", "1.000"]


def test_annotate_allele_sources():
    srcs = immtools.allele_sources()
    assert srcs["vdjonline"]["species"] == "human" and "Mikelov" in srcs["vdjonline"]["citation"]
    pdb = DATA / "1mi5_tcr_pmhc.pdb"
    default = immtools.annotate(pdb, chains="D")
    assert default == immtools.annotate(pdb, chains="D", freq="vdjonline")
    assert default[0]["closest_common_allele"].startswith("TRAV26-2")
    with pytest.raises(ValueError):
        immtools.annotate(pdb, freq="vdjonline/XYZ")


def test_cdr_definitions():
    pdb = DATA / "3qdg_rcsb.pdb"
    standard = immtools.cdrs(pdb)
    junction = immtools.cdrs(DATA / "3qdg_rcsb.cif", definition="imgt_junction")
    custom = immtools.cdrs(pdb, ranges={3: (105, 118)})
    assert len(standard) == len(junction) == len(custom) == 6
    for original, full, partial in zip(standard, junction, custom):
        if original["cdr"] == "CDR3":
            assert full["sequence"] == "C" + original["sequence"] + "F"
            assert partial["sequence"] == original["sequence"] + "F"
            assert full["residues"][1:-1] == original["residues"]
        else:
            assert original == full == partial
    assert immtools.cdrs(pdb) == standard


def test_cdr_overrides():
    pdb = DATA / "3qdg_rcsb.pdb"
    rows = immtools.cdrs(pdb, definition="imgt_junction", ranges={1: (27, 27), 3: (105, 117)})
    assert [r["length"] for r in rows if r["cdr"] == "CDR1"] == [1, 1]
    assert [r["sequence"] for r in rows if r["cdr"] == "CDR3"] == ["AVNFGGGKLI", "ASSLSFGTEAF"]
    with pytest.raises(ValueError):
        immtools.cdrs(pdb, definition="unknown")
    for ranges in ({4: (1, 2)}, {3: (118, 105)}, {1: (0, 27)}, {2: (56, 129)}, {3: (105,)}):
        with pytest.raises(ValueError):
            immtools.cdrs(pdb, ranges=ranges)
