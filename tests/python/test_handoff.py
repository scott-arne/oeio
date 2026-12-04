"""Contracts of the static-build molecule hand-off functions.

The hand-off functions are compiled into every build, so these tests run on
shared and static builds alike; ``scripts/test_static.sh`` runs the static
lane.
"""

import oeio
import pytest
from oeio import oeio as swig
from openeye import oechem, oegrid

HANDOFF_FAILED = "oeio: static-build molecule hand-off failed"

TINY_PDB = (
    "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n"
    "END\n"
)


def _encode(mol):
    return oechem.OEWriteMolToBytes(oechem.OEFormat_OEB, False, mol)


def _decode(data, cls):
    mol = cls()
    assert oechem.OEReadMolFromBytes(mol, oechem.OEFormat_OEB, False, data)
    return mol


def _tagged_sdf(tmp_path):
    """Write a one-record SDF titled ethanol with SD tag foo=bar."""
    path = str(tmp_path / "tagged.sdf")
    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CCO")
    mol.SetTitle("ethanol")
    oechem.OESetSDData(mol, "foo", "bar")
    ofs = oechem.oemolostream(path)
    oechem.OEWriteMolecule(ofs, mol)
    ofs.close()
    return path


def _tagged_graph():
    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CCO")
    mol.SetTitle("ethanol")
    oechem.OESetSDData(mol, "foo", "bar")
    return mol


class TestReadHandoff:
    @pytest.mark.parametrize("kind, cls", [("mc", oechem.OEMol), ("graph", oechem.OEGraphMol)])
    def test_next_oeb_carries_title_and_sd_data(self, tmp_path, kind, cls):
        reader = oeio.read(_tagged_sdf(tmp_path))
        mol = _decode(reader._handle.next_oeb(kind), cls)
        assert mol.GetTitle() == "ethanol"
        # An SDF read into an OEMol puts each record's SD tags on the conformer.
        holder = mol.GetActive() if kind == "mc" else mol
        assert oechem.OEGetSDData(holder, "foo") == "bar"

    def test_next_oeb_mc_keeps_every_conformer(self, multiconf_oeb):
        reader = oeio.read(multiconf_oeb)
        mol = _decode(reader._handle.next_oeb("mc"), oechem.OEMol)
        assert (mol.GetTitle(), mol.NumConfs()) == ("ethanol_mc", 3)

    def test_next_oeb_returns_none_at_end_of_stream(self, tmp_path):
        reader = oeio.read(_tagged_sdf(tmp_path))
        assert reader._handle.next_oeb("graph") is not None
        assert reader._handle.next_oeb("graph") is None

    def test_next_oeb_raises_the_source_format_error(self, fchk_bad_z_file):
        reader = oeio.read(fchk_bad_z_file)
        with pytest.raises(oeio.FormatError):
            reader._handle.next_oeb("mc")

    def test_unknown_kind_raises_value_error_without_reading(self, tmp_path):
        reader = oeio.read(_tagged_sdf(tmp_path))
        with pytest.raises(ValueError, match="unknown molecule kind"):
            reader._handle.next_oeb("query")
        assert reader._handle.next_oeb("graph") is not None

    def test_next_grids_oeb_unknown_kind_raises_value_error(self, mo_cube_file):
        reader = oeio.read(mo_cube_file)
        with pytest.raises(ValueError, match="unknown molecule kind"):
            reader._handle.next_grids_oeb("query", [oegrid.OEScalarGrid()])

    def test_next_grid_tuple_oeb_unknown_kind_raises_value_error(self, mo_cube_file):
        reader = oeio.read(mo_cube_file)
        with pytest.raises(ValueError, match="unknown molecule kind"):
            reader._handle.next_grid_tuple_oeb("query")

    def test_next_grids_oeb_fills_grids_and_reports_n(self, mo_cube_file):
        reader = oeio.read(mo_cube_file)
        g0 = oegrid.OEScalarGrid()
        n, data = reader._handle.next_grids_oeb("mc", [g0])
        assert n == 3
        assert g0.GetValues()[0] == 0.0
        assert _decode(data, oechem.OEMol).NumAtoms() > 0
        assert reader._handle.next_grids_oeb("mc", [g0]) is None

    def test_next_grid_tuple_oeb_returns_bytes_and_grids(self, mo_cube_file):
        reader = oeio.read(mo_cube_file)
        data, grids = reader._handle.next_grid_tuple_oeb("mc")
        assert len(grids) == 3
        assert grids[2].GetValues()[1] == 12.0
        assert _decode(data, oechem.OEMol).NumAtoms() > 0
        assert reader._handle.next_grid_tuple_oeb("mc") is None


class TestWriteHandoff:
    @pytest.mark.parametrize("kind", ["mc", "graph"])
    def test_append_oeb_writes_title_and_sd_data(self, tmp_path, kind):
        mol = oechem.OEMol(_tagged_graph()) if kind == "mc" else _tagged_graph()
        path = str(tmp_path / "out.sdf")
        with oeio.write(path) as writer:
            assert writer.append_oeb(_encode(mol), kind) is True
        with oechem.oemolistream(path) as ifs:
            back = next(iter(ifs.GetOEGraphMols()))
        assert (back.GetTitle(), oechem.OEGetSDData(back, "foo")) == ("ethanol", "bar")

    def test_append_oeb_mc_keeps_every_conformer_and_its_data(self, tmp_path):
        # Built in Python, not read through oeio, so only Python's OEChem has
        # touched it before the hand-off.
        mol = oechem.OEMol()
        oechem.OESmilesToMol(mol, "CCO")
        coords = oechem.OEFloatArray(mol.NumAtoms() * 3)
        mol.GetCoords(coords)
        mol.NewConf(coords)
        mol.NewConf(coords)
        for i, conf in enumerate(mol.GetConfs()):
            conf.SetTitle(f"conf{i}")
            oechem.OESetSDData(conf, "index", str(i))
        out = str(tmp_path / "out.oeb")
        with oeio.write(out) as writer:
            assert writer.append_oeb(_encode(mol), "mc") is True
        with oechem.oemolistream(out) as ifs:
            back = oechem.OEMol()
            assert oechem.OEReadMolecule(ifs, back)
        assert [(c.GetTitle(), oechem.OEGetSDData(c, "index")) for c in back.GetConfs()] == [
            ("conf0", "0"), ("conf1", "1"), ("conf2", "2")]

    def test_append_oeb_rejects_bytes_that_are_not_oeb(self, tmp_path):
        with oeio.write(str(tmp_path / "out.sdf")) as writer, pytest.raises(
            oeio.FormatError, match=HANDOFF_FAILED
        ):
            writer.append_oeb(b"not oeb", "graph")

    def test_append_oeb_unknown_kind_raises_value_error(self, tmp_path):
        with oeio.write(str(tmp_path / "out.sdf")) as writer, pytest.raises(
            ValueError, match="unknown molecule kind"
        ):
            writer.append_oeb(_encode(_tagged_graph()), "query")

    def test_append_grids_oeb_unknown_kind_raises_value_error(self, mo_cube_file, tmp_path):
        with oeio.read(mo_cube_file) as reader:
            mol, grids = next(iter(reader.with_grids()))
        with oeio.write(str(tmp_path / "out.cube")) as writer, pytest.raises(
            ValueError, match="unknown molecule kind"
        ):
            writer.append_grids_oeb(_encode(mol), "query", list(grids))

    def test_append_grids_oeb_writes_a_cube(self, mo_cube_file, tmp_path):
        with oeio.read(mo_cube_file) as reader:
            mol, grids = next(iter(reader.with_grids()))
        out = str(tmp_path / "out.cube")
        with oeio.write(out) as writer:
            assert writer.append_grids_oeb(_encode(mol), "mc", list(grids)) is True
        with oeio.read(out) as reader:
            _, back = next(iter(reader.with_grids()))
        assert len(back) == 3
        assert back[2].GetValues()[1] == 12.0


class TestSerializerHandoff:
    def test_to_bytes_oeb_writes_title_and_sd_data(self):
        sdf = swig._mol_to_bytes_oeb(_encode(_tagged_graph()), "graph",
                                     oechem.OEFormat_SDF, 0, False)
        back = oechem.OEGraphMol()
        assert oechem.OEReadMolFromBytes(back, oechem.OEFormat_SDF, False, sdf)
        assert (back.GetTitle(), oechem.OEGetSDData(back, "foo")) == ("ethanol", "bar")

    def test_to_string_oeb_writes_an_atomless_molecule(self):
        mol = oechem.OEGraphMol()
        mol.SetTitle("x")
        oechem.OESetSDData(mol, "k", "v")
        text = swig._mol_to_string_oeb(_encode(mol), "graph", oechem.OEFormat_SDF, 0)
        assert text.splitlines()[0] == "x"
        assert "<k>\nv\n" in text

    def test_to_bytes_oeb_rejects_bytes_that_are_not_oeb(self):
        with pytest.raises(oeio.FormatError, match=HANDOFF_FAILED):
            swig._mol_to_bytes_oeb(b"not oeb", "graph", oechem.OEFormat_SDF, 0, False)

    def test_from_bytes_oeb_parses_and_returns_oeb(self):
        sdf = oechem.OEWriteMolToBytes(oechem.OEFormat_SDF, False, _tagged_graph())
        mol = _decode(swig._mol_from_bytes_oeb("graph", sdf, oechem.OEFormat_SDF, 0, False),
                      oechem.OEGraphMol)
        assert (mol.GetTitle(), oechem.OEGetSDData(mol, "foo")) == ("ethanol", "bar")

    def test_from_bytes_oeb_returns_none_when_parsing_fails(self):
        assert swig._mol_from_bytes_oeb("graph", b"not a molecule",
                                        oechem.OEFormat_SDF, 0, False) is None

    def test_from_string_oeb_parses_smiles(self):
        mol = _decode(swig._mol_from_string_oeb("mc", "CCO ethanol", oechem.OEFormat_SMI, 0),
                      oechem.OEMol)
        assert (mol.NumAtoms(), mol.GetTitle()) == (3, "ethanol")

    def test_token_forms_round_trip_mmcif(self):
        pdb = oechem.OEGraphMol()
        assert oechem.OEReadMolFromString(pdb, oechem.OEFormat_PDB, False, TINY_PDB)
        text = swig._mol_to_string_token_oeb(_encode(pdb), "graph", "cif", 0)
        assert "_atom_site" in text
        mol = _decode(swig._mol_from_string_token_oeb("graph", text, "cif", 0),
                      oechem.OEGraphMol)
        assert mol.NumAtoms() == 1
        data = swig._mol_to_bytes_token_oeb(_encode(pdb), "graph", "cif", 0, True)
        mol = _decode(swig._mol_from_bytes_token_oeb("graph", data, "cif", 0, True),
                      oechem.OEGraphMol)
        assert mol.NumAtoms() == 1

    @pytest.mark.parametrize("call", [
        lambda: swig._mol_to_bytes_oeb(b"", "query", oechem.OEFormat_SDF, 0, False),
        lambda: swig._mol_to_string_oeb(b"", "query", oechem.OEFormat_SDF, 0),
        lambda: swig._mol_from_bytes_oeb("query", b"", oechem.OEFormat_SDF, 0, False),
        lambda: swig._mol_from_string_oeb("query", "", oechem.OEFormat_SMI, 0),
        lambda: swig._mol_to_bytes_token_oeb(b"", "query", "cif", 0, False),
        lambda: swig._mol_to_string_token_oeb(b"", "query", "cif", 0),
        lambda: swig._mol_from_string_token_oeb("query", "", "cif", 0),
        lambda: swig._mol_from_bytes_token_oeb("query", b"", "cif", 0, False),
    ])
    def test_unknown_kind_raises_value_error(self, call):
        with pytest.raises(ValueError, match="unknown molecule kind"):
            call()


class TestPythonDecode:
    def test_decode_accepts_an_atomless_molecule(self):
        mol = oechem.OEGraphMol()
        mol.SetTitle("x")
        oechem.OESetSDData(mol, "k", "v")
        back = oechem.OEGraphMol()
        swig._decode_oeb(back, _encode(mol))
        assert (back.GetTitle(), oechem.OEGetSDData(back, "k")) == ("x", "v")

    def test_decode_rejects_bytes_that_are_not_oeb(self):
        with pytest.raises(oeio.FormatError, match=HANDOFF_FAILED):
            swig._decode_oeb(oechem.OEGraphMol(), b"not oeb")

    @pytest.mark.parametrize("cls, kind", [(oechem.OEMol, "mc"), (oechem.OEGraphMol, "graph"),
                                           (oechem.OEQMol, "graph")])
    def test_handoff_kind(self, cls, kind):
        assert swig._handoff_kind(cls()) == kind


class TestNonMoleculeArguments:
    """A non-molecule fails with oeio's TypeError before any record is consumed."""

    @pytest.mark.parametrize("bad", [None, 3, "CCO"])
    def test_read_into_does_not_consume_a_record(self, tmp_path, bad):
        with oeio.read(_tagged_sdf(tmp_path)) as reader:
            with pytest.raises(TypeError):
                reader.read_into(bad)
            assert reader.read_into(oechem.OEGraphMol()) is True

    def test_to_bytes_rejects_none(self):
        with pytest.raises(TypeError):
            oeio.to_bytes(None)

    def test_to_string_rejects_none(self):
        with pytest.raises(TypeError):
            oeio.to_string(None, "sdf")

    def test_append_rejects_none(self, tmp_path):
        with oeio.write(str(tmp_path / "out.sdf")) as writer, pytest.raises(TypeError):
            writer.append(None)
