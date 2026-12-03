"""Tests for oeio's native mmCIF reader/writer from Python."""

import gzip
from pathlib import Path

import pytest
from openeye import oechem

import oeio

DATA = Path(__file__).resolve().parents[1] / "data" / "mmcif"


def _pairs(mol):
    return [(p.GetTag(), p.GetValue()) for p in oechem.OEGetPDBDataPairs(mol)]


class TestMmcifRead:
    def test_schrodinger_file_has_seqres_for_chain_r(self):
        with oeio.read(str(DATA / "schrodinger_style.cif")) as reader:
            mol = next(reader)
        seqres = [v for t, v in _pairs(mol) if t == "SEQRES"]
        assert seqres and seqres[0].split()[1] == "R"
        assert oechem.OEHasMMCIFData(mol)

    def test_pdb_read_pairs_visible(self):
        with oeio.read(str(DATA / "1crn.pdb.gz")) as reader:
            mol = next(reader)
        assert any(t == "SEQRES" for t, _ in _pairs(mol))

    def test_non_utf8_header_byte_does_not_fail_read(self, tmp_path):
        path = tmp_path / "latin1.pdb"
        path.write_bytes(
            b"HEADER    CAF\xc9" + b" " * 36 + b"01-JAN-20   9ZZZ\n"
            b"ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n"
            b"END\n")
        with oeio.read(str(path)) as reader:
            mol = next(reader)
        assert mol.NumAtoms() == 1
        assert oechem.OEHasPDBData(mol, "HEADER")

    def test_interleaved_model_rows_rejoin_their_model(self, tmp_path):
        path = tmp_path / "interleaved.cif"
        path.write_text(
            "data_interleaved\nloop_\n"
            "_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n"
            "_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n"
            "_atom_site.label_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n"
            "_atom_site.Cartn_z\n_atom_site.auth_seq_id\n_atom_site.auth_asym_id\n"
            "_atom_site.pdbx_PDB_model_num\n"
            "ATOM 1 N N  GLY A 1 0.000 0.000 0.000 1 A 1\n"
            "ATOM 3 N N  GLY A 1 0.100 0.000 0.000 1 A 2\n"
            "ATOM 2 C CA GLY A 1 1.458 0.000 0.000 1 A 1\n"
            "ATOM 4 C CA GLY A 1 1.558 0.000 0.000 1 A 2\n")
        with oeio.read(str(path)) as reader:
            mols = [oechem.OEGraphMol(m) for m in reader]
        assert [m.NumAtoms() for m in mols] == [2, 2]
        assert oeio.from_string(path.read_text(), "mmcif").NumAtoms() == 2


class TestMmcifWrite:
    def test_python_side_seqres_edit_reaches_file(self, tmp_path):
        with oeio.read(str(DATA / "1crn.pdb.gz")) as reader:
            mol = next(reader)
        oechem.OEDeletePDBData(mol, "SEQRES")
        oechem.OEAddPDBData(mol, "SEQRES", "   1 A    2  THR CYS")
        out = tmp_path / "edited.cif"
        with oeio.write(str(out)) as writer:
            writer.append(mol)
        text = out.read_text()
        assert "_entity_poly_seq" in text
        assert "THR" in text and text.count("_entity_poly_seq.mon_id") == 1
        with oeio.read(str(out)) as reader:
            back = next(reader)
        assert [v for t, v in _pairs(back) if t == "SEQRES"] == ["   1 A    2  THR CYS"]
        # the caller's molecule is unchanged by the write bridge
        assert [v for t, v in _pairs(mol) if t == "SEQRES"] == ["   1 A    2  THR CYS"]

    def test_round_trip_through_cif_preserves_header(self, tmp_path):
        with oeio.read(str(DATA / "3htb.pdb.gz")) as reader:
            mol = next(reader)
        out = tmp_path / "3htb.cif"
        with oeio.write(str(out)) as writer:
            writer.append(mol)
        with oeio.read(str(out)) as reader:
            back = next(reader)
        tags = {t.strip() for t, _ in _pairs(back)}
        assert {"HEADER", "COMPND", "SOURCE", "SEQRES", "HELIX", "SHEET", "REVDAT", "JRNL"} <= tags

    def test_nan_coordinate_is_a_write_error(self):
        with oeio.read(str(DATA / "1crn.pdb.gz")) as reader:
            mol = next(reader)
        atom = next(iter(mol.GetAtoms()))
        _, y, z = mol.GetCoords(atom)
        mol.SetCoords(atom, oechem.OEFloatArray([float("nan"), y, z]))
        with pytest.raises(oeio.FormatError, match="non-finite"):
            oeio.to_string(mol, "mmcif")


def _edited_1crn():
    """Read 1crn and replace its SEQRES from Python, as a caller would."""
    with oeio.read(str(DATA / "1crn.pdb.gz")) as reader:
        mol = next(reader)
    oechem.OEDeletePDBData(mol, "SEQRES")
    oechem.OEAddPDBData(mol, "SEQRES", "   1 A    2  THR CYS")
    return mol


def _seqres(mol):
    return [v for t, v in _pairs(mol) if t == "SEQRES"]


def _poly_seq_monomers(text):
    """Return the ``_entity_poly_seq.mon_id`` column of an mmCIF text."""
    lines = text.splitlines()
    start = lines.index("_entity_poly_seq.mon_id") + 1
    rows = []
    for line in lines[start:]:
        if not line or line.startswith(("#", "_", "loop_")):
            break
        rows.append(line.split()[-1])
    return rows


class TestMmcifTokens:
    """The ``cif``/``mmcif`` serialization tokens carry PDB pairs and the block."""

    def test_to_string_carries_python_side_seqres_edit(self):
        mol = _edited_1crn()
        text = oeio.to_string(mol, "cif")
        assert _poly_seq_monomers(text) == ["THR", "CYS"]
        # the caller's molecule is unchanged by the write bridge
        assert _seqres(mol) == ["   1 A    2  THR CYS"]

    def test_to_string_of_oechem_read_molecule_carries_pairs(self):
        # Read through Python's oechem, so every pair lives in Python's
        # registry and only the write bridge can hand them to the converter.
        ifs = oechem.oemolistream(str(DATA / "1crn.pdb.gz"))
        mol = oechem.OEGraphMol()
        assert oechem.OEReadMolecule(ifs, mol)
        oechem.OEDeletePDBData(mol, "SEQRES")
        oechem.OEAddPDBData(mol, "SEQRES", "   1 A    2  THR CYS")
        assert _poly_seq_monomers(oeio.to_string(mol, "mmcif")) == ["THR", "CYS"]
        assert _seqres(mol) == ["   1 A    2  THR CYS"]

    def test_from_string_pairs_and_block_visible(self):
        text = oeio.to_string(_edited_1crn(), "cif")
        back = oeio.from_string(text, "mmcif")
        assert _seqres(back) == ["   1 A    2  THR CYS"]
        assert oechem.OEHasMMCIFData(back)

    def test_from_string_into_pairs_visible(self):
        text = (DATA / "schrodinger_style.cif").read_text()
        dst = oechem.OEGraphMol()
        assert oeio.from_string_into(dst, text, "mmcif") is True
        seqres = _seqres(dst)
        assert seqres and seqres[0].split()[1] == "R"
        assert oechem.OEHasMMCIFData(dst)

    def test_bytes_round_trip_carries_seqres_edit(self):
        mol = _edited_1crn()
        data = oeio.to_bytes(mol, "cif", gzip=True)
        assert _poly_seq_monomers(gzip.decompress(data).decode()) == ["THR", "CYS"]
        assert _seqres(mol) == ["   1 A    2  THR CYS"]
        back = oeio.from_bytes(data, "cif", gzip=True)
        assert _seqres(back) == ["   1 A    2  THR CYS"]
        assert oechem.OEHasMMCIFData(back)

    def test_from_bytes_into_pairs_visible(self):
        data = oeio.to_bytes(_edited_1crn(), "mmcif")
        dst = oechem.OEMol()
        assert oeio.from_bytes_into(dst, data, "mmcif") is True
        assert _seqres(dst) == ["   1 A    2  THR CYS"]
        assert oechem.OEHasMMCIFData(dst)


_STATIC = oeio.oeio._NEEDS_DATA_REATTACH
static_only = pytest.mark.skipif(
    not _STATIC, reason="the oeio-registry copy is only separate on a static build")


def _latin1_pdb(tmp_path):
    """Write a PDB whose HEADER and REMARK carry the Latin-1 byte 0xC9."""
    path = tmp_path / "latin1.pdb"
    path.write_bytes(
        b"HEADER    CAF\xc9" + b" " * 36 + b"01-JAN-20   9ZZZ\n"
        b"REMARK   1 CAF\xc9 REMARK\n"
        b"ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n"
        b"END\n")
    return path


def _colliding_remarks_pdb(tmp_path):
    """Write a PDB with two REMARKs that differ only in a non-UTF-8 byte.

    0xC9 and 0xD1 both become U+FFFD in Python's copy, so the two REMARKs
    look the same from Python.
    """
    path = tmp_path / "colliding.pdb"
    path.write_bytes(
        b"HEADER    CAF\xc9" + b" " * 36 + b"01-JAN-20   9ZZZ\n"
        b"REMARK   1 ONE\xc9\n"
        b"REMARK   1 ONE\xd1\n"
        b"ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n"
        b"END\n")
    return path


def _read_first(path):
    with oeio.read(str(path)) as reader:
        return next(reader)


def _write(mol, path):
    with oeio.write(str(path)) as writer:
        writer.append(mol)
    return path.read_bytes()


def _latin1_mmcif_block_mol(tmp_path):
    """Read, through Python's oechem, a 1crn mmCIF whose block has byte 0xC9."""
    text = gzip.decompress((DATA / "1crn.cif.gz").read_bytes())
    text = text.replace(b"_struct.entry_id                  1CRN",
                        b"_struct.entry_id                  'CAF\xc9'", 1)
    path = tmp_path / "latin1.cif"
    path.write_bytes(text)
    ifs = oechem.oemolistream(str(path))
    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(ifs, mol)
    assert oechem.OEHasMMCIFData(mol)
    return mol


class TestNonUtf8Bytes:
    """A byte that is not UTF-8 survives read -> write unchanged."""

    def test_latin1_byte_survives_write_to_cif(self, tmp_path):
        mol = _read_first(_latin1_pdb(tmp_path))
        data = _write(mol, tmp_path / "out.cif")
        assert b"CAF\xc9" in data
        assert b"\xef\xbf\xbd" not in data

    def test_latin1_byte_survives_write_to_pdb(self, tmp_path):
        mol = _read_first(_latin1_pdb(tmp_path))
        data = _write(mol, tmp_path / "out.pdb")
        assert data.startswith(b"HEADER    CAF\xc9")
        assert b"REMARK   1 CAF\xc9 REMARK" in data
        assert b"\xef\xbf\xbd" not in data

    def test_latin1_byte_survives_pdb_cif_pdb(self, tmp_path):
        mol = _read_first(_latin1_pdb(tmp_path))
        cif = tmp_path / "mid.cif"
        _write(mol, cif)
        data = _write(_read_first(cif), tmp_path / "back.pdb")
        assert data.startswith(b"HEADER    CAF\xc9")
        assert b"\xef\xbf\xbd" not in data

    def test_latin1_byte_survives_to_bytes_cif(self, tmp_path):
        mol = _read_first(_latin1_pdb(tmp_path))
        data = oeio.to_bytes(mol, "cif")
        assert b"CAF\xc9" in data
        assert b"\xef\xbf\xbd" not in data

    def test_python_side_edit_on_latin1_molecule_reaches_file(self, tmp_path):
        mol = _read_first(_latin1_pdb(tmp_path))
        oechem.OEAddPDBData(mol, "SEQRES", "   1 A    2  THR CYS")
        text = _write(mol, tmp_path / "edited.cif").decode("utf-8", "replace")
        assert _poly_seq_monomers(text) == ["THR", "CYS"]
        assert _seqres(mol) == ["   1 A    2  THR CYS"]

    def test_python_side_edit_keeps_untouched_latin1_bytes(self, tmp_path):
        # Only the edited pair takes Python's text; HEADER and REMARK, which
        # Python holds with U+FFFD in place of the byte, are written as read.
        mol = _read_first(_latin1_pdb(tmp_path))
        oechem.OEAddPDBData(mol, "SEQRES", "   1 A    2  THR CYS")
        pdb = _write(mol, tmp_path / "edited.pdb")
        assert pdb.startswith(b"HEADER    CAF\xc9")
        assert b"REMARK   1 CAF\xc9 REMARK" in pdb
        assert b"SEQRES   1 A    2  THR CYS" in pdb
        assert b"\xef\xbf\xbd" not in pdb
        cif = oeio.to_bytes(mol, "cif")
        assert b"CAF\xc9" in cif
        assert b"\xef\xbf\xbd" not in cif
        assert _poly_seq_monomers(cif.decode("utf-8", "replace")) == ["THR", "CYS"]

    def test_python_side_edit_of_latin1_pair_wins(self, tmp_path):
        mol = _read_first(_latin1_pdb(tmp_path))
        oechem.OEDeletePDBData(mol, "REMARK")
        oechem.OEAddPDBData(mol, "REMARK", "   1 EDITED")
        pdb = _write(mol, tmp_path / "edited.pdb")
        assert pdb.startswith(b"HEADER    CAF\xc9")
        assert b"REMARK   1 EDITED" in pdb
        assert b"REMARK   1 CAF" not in pdb

    # On a static build, Python's oechem holds both REMARKs of
    # _colliding_remarks_pdb as the same text, so it cannot tell which one an
    # edit removed; a write may give each surviving REMARK its own bytes or
    # Python's text, never a removed one's. On a shared build Python sees the
    # bytes themselves and there is no collision.
    @static_only
    @pytest.mark.parametrize("edit", ["delete_first", "delete_second", "swap", "replace_first",
                                      "replace_second"])
    def test_colliding_latin1_pairs_never_write_removed_bytes(self, tmp_path, edit):
        mol = _read_first(_colliding_remarks_pdb(tmp_path))
        pairs = _pairs(mol)
        first, second = [i for i, (tag, _) in enumerate(pairs) if tag == "REMARK"]
        assert pairs[first] == pairs[second]
        own = {first: b"\xc9", second: b"\xd1"}
        if edit == "delete_first":
            del pairs[first]
            survivors = [own[second]]
        elif edit == "delete_second":
            del pairs[second]
            survivors = [own[first]]
        elif edit == "swap":
            # A swap alone leaves Python's pairs as they were; the added pair
            # makes the write merge instead of taking the unedited fast path.
            pairs[first], pairs[second] = pairs[second], pairs[first]
            pairs.append(("SEQRES", "   1 A    2  THR CYS"))
            survivors = [own[second], own[first]]
        elif edit == "replace_first":
            pairs[first] = ("REMARK", "   1 NEW")
            survivors = [own[second]]
        else:
            pairs[second] = ("REMARK", "   1 NEW")
            survivors = [own[first]]
        oechem.OEClearPDBData(mol)
        for tag, value in pairs:
            oechem.OEAddPDBData(mol, tag, value)

        pdb = _write(mol, tmp_path / "edited.pdb")
        # HEADER's byte has no colliding twin, so it is still written as read.
        assert pdb.startswith(b"HEADER    CAF\xc9")
        written = [line[len(b"REMARK   1 ONE"):] for line in pdb.splitlines()
                   if line.startswith(b"REMARK   1 ONE")]
        assert len(written) == len(survivors), pdb
        for got, mine in zip(written, survivors):
            assert got in (mine, b"\xef\xbf\xbd"), pdb
        removed = set(own.values()) - set(survivors)
        for raw in removed:
            assert b"REMARK   1 ONE" + raw not in pdb, pdb
        if edit.startswith("replace"):
            assert b"REMARK   1 NEW" in pdb

    @static_only
    def test_identical_latin1_pairs_keep_their_bytes_after_a_delete(self, tmp_path):
        # Repeated pairs whose kept bytes are identical are interchangeable,
        # so the survivor of a delete is written with those bytes.
        path = tmp_path / "twins.pdb"
        path.write_bytes(_colliding_remarks_pdb(tmp_path).read_bytes().replace(b"\xd1", b"\xc9"))
        mol = _read_first(path)
        pairs = _pairs(mol)
        del pairs[[tag for tag, _ in pairs].index("REMARK")]
        oechem.OEClearPDBData(mol)
        for tag, value in pairs:
            oechem.OEAddPDBData(mol, tag, value)
        pdb = _write(mol, tmp_path / "edited.pdb")
        assert pdb.count(b"REMARK   1 ONE\xc9") == 1
        assert b"\xef\xbf\xbd" not in pdb

    def test_non_utf8_mmcif_block_does_not_fail_write(self, tmp_path):
        mol = _latin1_mmcif_block_mol(tmp_path)
        assert oeio.to_bytes(mol, "cif")
        assert _write(mol, tmp_path / "out.pdb")
        assert oechem.OEHasMMCIFData(mol)


@static_only
class TestStaticBridgeState:
    """The oeio-registry copy ends each write in the state the read left it."""

    def test_ordinary_molecule_cpp_side_empty_after_read_and_write(self, tmp_path):
        for mol in (_read_first(DATA / "1crn.pdb.gz"), _edited_1crn()):
            assert oeio.oeio._bridge_pdb_pairs(mol) == []
            assert oeio.oeio._bridge_mmcif_block(mol) == ""
            _write(mol, tmp_path / "out.cif")
            assert oeio.oeio._bridge_pdb_pairs(mol) == []
            assert oeio.oeio._bridge_mmcif_block(mol) == ""

    def test_cpp_side_empty_after_token_writes(self):
        # Read through Python's oechem, so every pair lives in Python's
        # registry and each write has to lend them to C++ and take them back.
        ifs = oechem.oemolistream(str(DATA / "1crn.pdb.gz"))
        mol = oechem.OEGraphMol()
        assert oechem.OEReadMolecule(ifs, mol)
        assert oechem.OEHasPDBData(mol, "SEQRES")
        assert oeio.oeio._bridge_pdb_pairs(mol) == []
        oeio.to_string(mol, "cif")
        oeio.to_bytes(mol, "mmcif", gzip=True)
        assert oeio.oeio._bridge_pdb_pairs(mol) == []
        assert oeio.oeio._bridge_mmcif_block(mol) == ""
        # A write that fails part-way hands the pairs back too.
        oechem.OEAddPDBData(mol, "USER  ", "line one\n;line two")
        with pytest.raises(oeio.FormatError):
            oeio.to_string(mol, "cif")
        assert oeio.oeio._bridge_pdb_pairs(mol) == []
        assert oeio.oeio._bridge_mmcif_block(mol) == ""

    def test_latin1_cpp_copy_kept_through_edit_and_write(self, tmp_path):
        mol = _read_first(_latin1_pdb(tmp_path))
        before = oeio.oeio._bridge_pdb_pairs(mol)
        assert any(t == "HEADER" and "CAF\udcc9" in v for t, v in before)
        oechem.OEAddPDBData(mol, "SEQRES", "   1 A    2  THR CYS")
        _write(mol, tmp_path / "edited.cif")
        assert oeio.oeio._bridge_pdb_pairs(mol) == before

    def test_non_utf8_mmcif_block_reaches_bridge(self, tmp_path):
        mol = _latin1_mmcif_block_mol(tmp_path)
        block = oechem.OEGetMMCIFData(mol)
        oeio.oeio._bridge_apply(mol, [], block)
        assert oeio.oeio._bridge_mmcif_block(mol) == block
        oeio.oeio._bridge_clear(mol)
