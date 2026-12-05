"""Tests for oeio Python bindings."""

import pytest
from openeye import oechem


class TestRead:
    """Test oeio.read() molecule reading."""

    def test_read_sdf(self, sdf_file):
        """Read SDF and verify molecule count."""
        import oeio

        mols = list(oeio.read(sdf_file))
        assert len(mols) == 2

    def test_read_smi(self, smi_file):
        """Read SMILES and verify molecule count."""
        import oeio

        mols = list(oeio.read(smi_file))
        assert len(mols) == 3

    def test_read_returns_oemol(self, sdf_file):
        """Default iteration yields oechem.OEMol instances."""
        import oeio

        for mol in oeio.read(sdf_file):
            assert isinstance(mol, oechem.OEMol)

    def test_read_preserves_conformers(self, multiconf_oeb):
        """Default OEMol iteration preserves multi-conformer records."""
        import oeio

        mols = list(oeio.read(multiconf_oeb))
        assert len(mols) == 1
        assert mols[0].NumConfs() == 3

    def test_read_preserves_titles(self, sdf_file):
        """Molecule titles are preserved through read."""
        import oeio

        titles = [mol.GetTitle() for mol in oeio.read(sdf_file)]
        assert titles == ["ethanol", "benzene"]

    def test_read_preserves_atoms(self, sdf_file):
        """Atom counts are correct after reading."""
        import oeio

        atom_counts = [mol.NumAtoms() for mol in oeio.read(sdf_file)]
        assert atom_counts == [3, 6]  # ethanol, benzene heavy atoms


class TestWrite:
    """Test oeio.write() molecule writing."""

    def test_write_sdf(self, sdf_file, tmp_path):
        """Write SDF via context manager, read back and verify."""
        import oeio

        out_path = str(tmp_path / "output.sdf")
        with oeio.write(out_path) as writer:
            for mol in oeio.read(sdf_file):
                writer.append(mol)

        # Verify by reading back via OEChem
        ifs = oechem.oemolistream()
        assert ifs.open(out_path)
        count = 0
        mol = oechem.OEGraphMol()
        while oechem.OEReadMolecule(ifs, mol):
            count += 1
        assert count == 2

    def test_write_context_manager(self, sdf_file, tmp_path):
        """Context manager protocol works correctly."""
        import oeio

        out_path = str(tmp_path / "ctx.sdf")
        writer = oeio.write(out_path)
        assert hasattr(writer, "__enter__")
        assert hasattr(writer, "__exit__")

        with writer as w:
            assert w is writer
            for mol in oeio.read(sdf_file):
                w.append(mol)

    def test_roundtrip_preserves_titles(self, sdf_file, tmp_path):
        """Titles survive a read-write-read roundtrip."""
        import oeio

        out_path = str(tmp_path / "roundtrip.sdf")
        with oeio.write(out_path) as writer:
            for mol in oeio.read(sdf_file):
                writer.append(mol)

        titles = [mol.GetTitle() for mol in oeio.read(out_path)]
        assert titles == ["ethanol", "benzene"]

    def test_write_preserves_conformers_on_disk(self, multiconf_oeb, tmp_path):
        """read(OEMol) -> write -> read-back preserves multi-conformer records on disk."""
        import oeio

        out_path = str(tmp_path / "mc_out.oeb")
        with oeio.write(out_path) as writer:
            for mol in oeio.read(multiconf_oeb):
                writer.append(mol)
        back = list(oeio.read(out_path))
        assert len(back) == 1
        assert back[0].NumConfs() == 3

    def test_read_write_composed_roundtrip(self, sdf_file, tmp_path):
        """read -> append -> read-back round-trips molecule titles."""
        import oeio

        out_path = str(tmp_path / "composed.sdf")
        with oeio.write(out_path) as writer:
            for mol in oeio.read(sdf_file):
                writer.append(mol)
        titles = [m.GetTitle() for m in oeio.read(out_path)]
        assert titles == ["ethanol", "benzene"]

    def test_append_returns_true_on_success(self, ethanol_mol, tmp_path):
        """append() reports a successful write as True."""
        import oeio

        with oeio.write(str(tmp_path / "ok.sdf")) as writer:
            assert writer.append(ethanol_mol) is True


def _sd_pairs(path):
    """Return (title, {tag: value}) for each record in ``path``, read via OEChem."""
    with oechem.oemolistream(str(path)) as ifs:
        return [
            (mol.GetTitle(), {d.GetTag(): d.GetValue() for d in oechem.OEGetSDDataPairs(mol)})
            for mol in ifs.GetOEGraphMols()
        ]


@pytest.fixture
def tagged_sdf(tmp_path):
    """Write a one-record SDF carrying the SD tag foo=bar; return the path."""
    path = str(tmp_path / "tagged.sdf")
    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CCO")
    mol.SetTitle("ethanol")
    oechem.OESetSDData(mol, "foo", "bar")
    ofs = oechem.oemolostream(path)
    oechem.OEWriteMolecule(ofs, mol)
    ofs.close()
    return path


class TestWriteOEMolData:
    """Writing a single-conformer OEMol keeps conformer-level data.

    Reading an SDF into an OEMol puts each record's SD tags on the conformer,
    not the molecule, so the writer must carry conformer data through.
    """

    @pytest.mark.parametrize("ext", ["sdf", "oeb"])
    def test_conformer_sd_data_survives_write(self, tagged_sdf, tmp_path, ext):
        """SD tags read onto an OEMol's conformer are written back out."""
        import oeio

        out_path = tmp_path / f"out.{ext}"
        with oeio.write(str(out_path)) as writer:
            for mol in oeio.read(tagged_sdf):
                writer.append(mol)

        assert _sd_pairs(out_path) == [("ethanol", {"foo": "bar"})]

    def test_molecule_and_conformer_sd_data_are_both_written(self, tagged_sdf, tmp_path):
        """A molecule-level tag added after reading is written alongside the conformer's."""
        import oeio

        out_path = tmp_path / "merged.sdf"
        with oeio.write(str(out_path)) as writer:
            for mol in oeio.read(tagged_sdf):
                oechem.OESetSDData(mol, "added", "yes")
                writer.append(mol)

        assert _sd_pairs(out_path) == [("ethanol", {"foo": "bar", "added": "yes"})]

    def test_molecule_title_wins_and_keeps_conformer_data(self, tagged_sdf, tmp_path):
        """Renaming a single-conformer OEMol changes the written title without losing tags."""
        import oeio

        out_path = tmp_path / "renamed.sdf"
        with oeio.write(str(out_path)) as writer:
            for mol in oeio.read(tagged_sdf):
                mol.SetTitle("renamed")
                writer.append(mol)

        assert _sd_pairs(out_path) == [("renamed", {"foo": "bar"})]

    def test_renamed_write_leaves_caller_molecule_unchanged(self, tagged_sdf, tmp_path):
        """Writing a renamed OEMol does not alter the caller's conformer title."""
        import oeio

        with oeio.write(str(tmp_path / "out.sdf")) as writer:
            for mol in oeio.read(tagged_sdf):
                mol.SetTitle("renamed")
                writer.append(mol)
                assert mol.GetActive().GetTitle() == "ethanol"


class TestToBytesOEMolData:
    """to_bytes keeps a single-conformer OEMol's title and conformer data, like write()."""

    @pytest.mark.parametrize("fmt", ["oeb", "sdf"])
    def test_title_and_conformer_tag_survive(self, tagged_sdf, fmt):
        import oeio

        mol = next(iter(oeio.read(tagged_sdf)))
        data = oeio.to_bytes(mol, fmt)

        back = oeio.from_bytes(data, fmt)
        assert back.GetTitle() == "ethanol"
        assert oechem.OEGetSDData(back.GetActive(), "foo") == "bar"
        flat = oeio.from_bytes(data, fmt, mol_type=oechem.OEGraphMol)
        assert (flat.GetTitle(), oechem.OEGetSDData(flat, "foo")) == ("ethanol", "bar")

    @pytest.mark.parametrize("fmt", ["oeb", "sdf"])
    def test_molecule_title_wins(self, tagged_sdf, fmt):
        import oeio

        mol = next(iter(oeio.read(tagged_sdf)))
        mol.SetTitle("renamed")
        back = oeio.from_bytes(oeio.to_bytes(mol, fmt), fmt, mol_type=oechem.OEGraphMol)
        assert (back.GetTitle(), oechem.OEGetSDData(back, "foo")) == ("renamed", "bar")
        assert mol.GetActive().GetTitle() == "ethanol"

    def test_to_string_keeps_renamed_title_and_conformer_tag(self, tagged_sdf):
        import oeio

        mol = next(iter(oeio.read(tagged_sdf)))
        mol.SetTitle("renamed")
        text = oeio.to_string(mol, "sdf")
        back = oeio.from_string(text, "sdf", mol_type=oechem.OEGraphMol)
        assert (back.GetTitle(), oechem.OEGetSDData(back, "foo")) == ("renamed", "bar")
        assert mol.GetActive().GetTitle() == "ethanol"


class TestReadWriteKinds:
    """Each molecule kind keeps its data through oeio on shared and static builds."""

    def test_read_into_graphmol_keeps_class_title_and_tags(self, tagged_sdf):
        import oeio

        mol = oechem.OEGraphMol()
        with oeio.read(tagged_sdf) as reader:
            assert reader.read_into(mol) is True
        assert type(mol) is oechem.OEGraphMol
        assert (mol.GetTitle(), oechem.OEGetSDData(mol, "foo")) == ("ethanol", "bar")

    def test_sdf_to_oeb_to_sdf_keeps_title_and_every_tag(self, tmp_path):
        import oeio

        src = tmp_path / "in.sdf"
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, "CCO")
        mol.SetTitle("ethanol")
        oechem.OESetSDData(mol, "foo", "bar")
        oechem.OESetSDData(mol, "baz", "qux")
        ofs = oechem.oemolostream(str(src))
        oechem.OEWriteMolecule(ofs, mol)
        ofs.close()
        mid, out = tmp_path / "mid.oeb", tmp_path / "out.sdf"
        for source, target in [(src, mid), (mid, out)]:
            with oeio.write(str(target)) as writer:
                for m in oeio.read(str(source)):
                    writer.append(m)
        assert _sd_pairs(out) == [("ethanol", {"foo": "bar", "baz": "qux"})]

    def test_smarts_query_append_writes_atoms_and_title(self, tmp_path):
        import oeio

        query = oechem.OEQMol()
        assert oechem.OEParseSmarts(query, "C~C-[O,N]")
        query.SetTitle("query")
        out = tmp_path / "query.sdf"
        with oeio.write(str(out)) as writer:
            assert writer.append(query) is True
        lines = out.read_text().splitlines()
        assert lines[0] == "query"
        assert lines[3].split()[:2] == ["3", "2"]

    def test_atomless_molecule_append_writes_title_and_tag(self, tmp_path):
        import oeio

        mol = oechem.OEGraphMol()
        mol.SetTitle("x")
        oechem.OESetSDData(mol, "k", "v")
        out = tmp_path / "atomless.sdf"
        with oeio.write(str(out)) as writer:
            assert writer.append(mol) is True
        text = out.read_text()
        assert text.splitlines()[0] == "x"
        assert "<k>\nv\n" in text


class TestHandoffRouting:
    """Molecules cross as OEB only on static builds, and queries never do.

    A behavioural check is not possible for queries: a query read from SDF or
    OEB has no atom expressions on any build, and OEChem's own writers drop a
    SMARTS query's expressions, so the routing is what is checked.
    """

    @pytest.fixture
    def handoff_calls(self, monkeypatch):
        import oeio

        calls = []

        def spy(cls, name):
            original = getattr(cls, name)

            def wrapper(self, *args):
                calls.append(name)
                return original(self, *args)

            monkeypatch.setattr(cls, name, wrapper)

        spy(oeio.oeio._ReaderHandle, "next_oeb")
        spy(oeio.oeio._WriterHandle, "append_oeb")
        return calls

    @pytest.mark.parametrize("cls", [oechem.OEMol, oechem.OEGraphMol])
    def test_molecules_cross_as_oeb_only_on_static_builds(self, handoff_calls, tagged_sdf,
                                                          tmp_path, cls):
        import oeio

        with oeio.read(tagged_sdf) as reader:
            mols = list(reader.as_type(cls))
        with oeio.write(str(tmp_path / "out.sdf")) as writer:
            writer.append(mols[0])
        # One record, one end-of-stream read, one write.
        expected = ["next_oeb", "next_oeb", "append_oeb"] if oeio.oeio._STATIC_LINK else []
        assert handoff_calls == expected

    def test_queries_never_cross_as_oeb(self, handoff_calls, tagged_sdf, tmp_path):
        import oeio

        with oeio.read(tagged_sdf) as reader:
            queries = list(reader.as_type(oechem.OEQMol))
        assert [q.GetTitle() for q in queries] == ["ethanol"]
        with oeio.write(str(tmp_path / "out.sdf")) as writer:
            assert writer.append(queries[0]) is True
        assert handoff_calls == []
        assert _sd_pairs(tmp_path / "out.sdf")[0][0] == "ethanol"


class TestConfig:
    """ReaderConfig / WriterConfig passed to read() / write() take effect."""

    def test_writer_config_applies_output_flavor(self, tmp_path):
        """A WriterConfig output flavor matches oemolostream.SetFlavor output."""
        import oeio

        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, "c1ccccc1C(=O)O")
        mol.SetTitle("benzoic_acid")
        flavor = oechem.OEOFlavor_SMI_Kekule | oechem.OEOFlavor_SMI_Canonical

        ref_path = str(tmp_path / "ref.smi")
        ofs = oechem.oemolostream(ref_path)
        ofs.SetFlavor(oechem.OEFormat_SMI, flavor)
        oechem.OEWriteMolecule(ofs, mol)
        ofs.close()

        cfg = oeio.WriterConfig()
        cfg.oflavor_format = oechem.OEFormat_SMI
        cfg.oflavor = flavor
        out_path = str(tmp_path / "out.smi")
        with oeio.write(out_path, cfg) as writer:
            writer.append(mol)

        with open(out_path) as out, open(ref_path) as ref:
            assert out.read() == ref.read()

    def test_writer_config_format_overrides_extension(self, ethanol_mol, tmp_path):
        """WriterConfig.format writes that format regardless of the file extension."""
        import oeio

        cfg = oeio.WriterConfig()
        cfg.format = oechem.OEFormat_SDF
        out_path = tmp_path / "out.smi"
        with oeio.write(str(out_path), cfg) as writer:
            writer.append(ethanol_mol)

        assert out_path.read_text().rstrip().endswith("$$$$")

    def test_reader_config_applies_input_flavor(self, tmp_path):
        """A ReaderConfig input flavor changes what is read (PDB alternate locations)."""
        import oeio

        pdb_path = tmp_path / "altloc.pdb"
        pdb_path.write_text(
            "HETATM    1  C1 ALIG A   1       0.000   0.000   0.000  0.50 10.00           C\n"
            "HETATM    2  C1 BLIG A   1       0.500   0.000   0.000  0.50 10.00           C\n"
            "HETATM    3  O1  LIG A   1       1.400   0.000   0.000  1.00 10.00           O\n"
            "END\n"
        )

        cfg = oeio.ReaderConfig()
        cfg.iflavor_format = oechem.OEFormat_PDB
        cfg.iflavor = oechem.OEIFlavor_PDB_Default | oechem.OEIFlavor_PDB_ALTLOC

        default_atoms = [mol.NumAtoms() for mol in oeio.read(str(pdb_path))]
        altloc_atoms = [mol.NumAtoms() for mol in oeio.read(str(pdb_path), cfg)]
        assert default_atoms == [2]
        assert altloc_atoms == [3]

    def test_reader_config_format_overrides_extension(self, tagged_sdf, tmp_path):
        """ReaderConfig.format reads that format regardless of the file extension."""
        import shutil

        import oeio

        misnamed = tmp_path / "actually_sdf.smi"
        shutil.copy(tagged_sdf, misnamed)

        cfg = oeio.ReaderConfig()
        cfg.format = oechem.OEFormat_SDF
        titles = [mol.GetTitle() for mol in oeio.read(str(misnamed), cfg)]
        assert titles == ["ethanol"]

    def test_write_rejects_reader_config(self, tmp_path):
        """Passing a ReaderConfig to write() is a TypeError, not silently ignored."""
        import oeio

        with pytest.raises(TypeError):
            oeio.write(str(tmp_path / "out.sdf"), oeio.ReaderConfig())


class TestFilter:
    """Test oeio.filter() molecule filtering."""

    def test_filter_reduces_count(self, smi_file):
        """Filter removes molecules that don't match predicate."""
        import oeio

        heavy = list(oeio.filter(
            oeio.read(smi_file),
            lambda mol: mol.NumAtoms() > 1
        ))
        # ethanol (3) and benzene (6) pass; methane (1) fails
        assert len(heavy) == 2

    def test_filter_preserves_data(self, smi_file):
        """Filtered molecules retain their data."""
        import oeio

        titles = [mol.GetTitle() for mol in oeio.filter(
            oeio.read(smi_file),
            lambda mol: mol.NumAtoms() > 1
        )]
        assert titles == ["ethanol", "benzene"]


class TestTransform:
    """Test oeio.transform() molecule transformation."""

    def test_transform_modifies(self, smi_file):
        """Transform applies function to each molecule."""
        import oeio

        def add_prefix(mol):
            mol.SetTitle("mod_" + mol.GetTitle())

        titles = [mol.GetTitle() for mol in oeio.transform(
            oeio.read(smi_file), add_prefix
        )]
        assert titles == ["mod_ethanol", "mod_benzene", "mod_methane"]

    def test_transform_preserves_count(self, smi_file):
        """Transform does not change molecule count."""
        import oeio

        result = list(oeio.transform(
            oeio.read(smi_file),
            lambda mol: None  # no-op
        ))
        assert len(result) == 3


class TestHelperTypePreservation:
    """filter/transform preserve the input molecule type."""

    def test_filter_preserves_oemol_type(self, sdf_file):
        import oeio

        result = list(oeio.filter(oeio.read(sdf_file),
                                  lambda m: m.NumAtoms() > 1))
        assert all(isinstance(m, oechem.OEMol) for m in result)

    def test_transform_preserves_oemol_type(self, sdf_file):
        import oeio

        result = list(oeio.transform(oeio.read(sdf_file),
                                     lambda m: m.SetTitle("t")))
        assert all(isinstance(m, oechem.OEMol) for m in result)

    def test_filter_preserves_conformers(self, multiconf_oeb):
        """filter over a multi-conformer stream retains all conformers."""
        import oeio

        result = list(oeio.filter(oeio.read(multiconf_oeb), lambda _: True))
        assert len(result) == 1
        assert isinstance(result[0], oechem.OEMol)
        assert result[0].NumConfs() == 3

    def test_transform_preserves_conformers(self, multiconf_oeb):
        """no-op transform over a multi-conformer stream retains all conformers."""
        import oeio

        result = list(oeio.transform(oeio.read(multiconf_oeb), lambda _: None))
        assert len(result) == 1
        assert isinstance(result[0], oechem.OEMol)
        assert result[0].NumConfs() == 3


class TestFormats:
    """Test oeio.formats() format listing."""

    def test_formats_nonempty(self):
        """formats() returns at least one registered format."""
        import oeio

        fmts = oeio.formats()
        assert len(fmts) >= 1

    def test_formats_contains_oechem(self):
        """OEChem handler is registered."""
        import oeio

        names = [f.name for f in oeio.formats()]
        assert "OEChem" in names

    def test_format_info_fields(self):
        """FormatInfo objects have expected attributes."""
        import oeio

        fmt = oeio.formats()[0]
        assert hasattr(fmt, "name")
        assert hasattr(fmt, "extensions")
        assert hasattr(fmt, "description")
        assert hasattr(fmt, "supports_read")
        assert hasattr(fmt, "supports_write")


class TestVersion:
    """Test version information.

    The hardcoded version below is kept in sync with the rest of the repo
    via ``vrzn.toml``. Run ``vrzn bump`` (or ``vrzn set``) to update all
    version locations atomically.
    """

    def test_version_string(self):
        """__version__ is accessible and matches the expected release."""
        import oeio

        assert hasattr(oeio, "__version__")
        assert oeio.__version__ == "0.7.3"

    def test_version_info(self):
        """__version_info__ matches __version__."""
        import oeio

        assert hasattr(oeio, "__version_info__")
        assert oeio.__version_info__ == (0, 7, 3)


class TestReaderContextManager:
    """Test oeio.Reader context-manager and iteration semantics."""

    def test_read_as_context_manager(self, sdf_file):
        """`with oeio.read(...)` yields the same molecules as bare iteration."""
        import oeio

        with oeio.read(sdf_file) as reader:
            titles = [mol.GetTitle() for mol in reader]
        assert titles == ["ethanol", "benzene"]

    def test_iterate_after_close_raises(self, sdf_file):
        """Iterating a reader after close() raises ValueError."""
        import pytest
        import oeio

        reader = oeio.read(sdf_file)
        reader.close()
        with pytest.raises(ValueError, match="closed reader"):
            list(reader)

    def test_double_close_is_noop(self, sdf_file):
        """Calling close() twice is safe and does not raise."""
        import oeio

        reader = oeio.read(sdf_file)
        reader.close()
        reader.close()

    def test_read_without_context_manager(self, sdf_file):
        """`for mol in oeio.read(path):` still works without `with`."""
        import oeio

        titles = [mol.GetTitle() for mol in oeio.read(sdf_file)]
        assert titles == ["ethanol", "benzene"]

    def test_reader_is_exported(self, sdf_file):
        """oeio.read(...) returns an instance of the exported oeio.Reader."""
        import oeio

        reader = oeio.read(sdf_file)
        try:
            assert isinstance(reader, oeio.Reader)
        finally:
            reader.close()

    def test_iter_close_mid_iteration_raises(self, sdf_file):
        """Closing reader mid-iteration raises ValueError on next access."""
        import pytest
        import oeio

        reader = oeio.read(sdf_file)
        gen = iter(reader)
        next(gen)          # consume one
        reader.close()
        with pytest.raises(ValueError):
            next(gen)


class TestReadInto:
    """Test Reader.read_into() zero-copy reads."""

    def test_read_into_populates_caller_mol(self, sdf_file):
        import oeio

        mol = oechem.OEMol()
        count = 0
        with oeio.read(sdf_file) as reader:
            while reader.read_into(mol):
                assert mol.NumAtoms() > 0
                count += 1
        assert count == 2

    def test_read_into_preserves_conformers(self, multiconf_oeb):
        import oeio

        mol = oechem.OEMol()
        with oeio.read(multiconf_oeb) as reader:
            assert reader.read_into(mol)
            assert mol.NumConfs() == 3

    def test_read_into_reuses_buffer(self, sdf_file):
        """read_into does not allocate a new object per molecule."""
        import oeio

        mol = oechem.OEMol()
        ids = set()
        with oeio.read(sdf_file) as reader:
            while reader.read_into(mol):
                ids.add(id(mol))
        assert len(ids) == 1  # same object reused

    def test_read_into_closed_raises(self, sdf_file):
        import oeio

        reader = oeio.read(sdf_file)
        reader.close()
        with pytest.raises(ValueError):
            reader.read_into(oechem.OEMol())


class TestAsType:
    """Test Reader.as_type() typed iteration."""

    def test_as_type_oegraphmol(self, sdf_file):
        import oeio

        with oeio.read(sdf_file) as reader:
            for mol in reader.as_type(oechem.OEGraphMol):
                assert isinstance(mol, oechem.OEGraphMol)

    def test_as_type_oemol_preserves_conformers(self, multiconf_oeb):
        import oeio

        with oeio.read(multiconf_oeb) as reader:
            mols = list(reader.as_type(oechem.OEMol))
        assert len(mols) == 1
        assert mols[0].NumConfs() == 3

    def test_as_type_oeqmol(self, sdf_file):
        import oeio

        with oeio.read(sdf_file) as reader:
            mols = list(reader.as_type(oechem.OEQMol))
        assert len(mols) == 2
        assert all(isinstance(m, oechem.OEQMol) for m in mols)

    def test_as_type_rejects_non_molecule(self, sdf_file):
        import oeio

        with oeio.read(sdf_file) as reader:
            with pytest.raises(TypeError):
                list(reader.as_type(int))

    def test_as_type_closed_raises(self, sdf_file):
        import oeio

        reader = oeio.read(sdf_file)
        reader.close()
        with pytest.raises(ValueError):
            list(reader.as_type(oechem.OEGraphMol))

    def test_as_type_close_mid_iteration_raises(self, sdf_file):
        import oeio

        reader = oeio.read(sdf_file)
        gen = reader.as_type(oechem.OEGraphMol)
        next(gen)          # consume one molecule
        reader.close()
        with pytest.raises(ValueError):
            next(gen)      # resuming after close must raise ValueError, not AttributeError


class TestExceptions:
    """Test oeio exception hierarchy."""

    def test_exception_hierarchy(self):
        """FormatError and FileError subclass Error, which subclasses RuntimeError."""
        import oeio

        assert issubclass(oeio.Error, RuntimeError)
        assert issubclass(oeio.FormatError, oeio.Error)
        assert issubclass(oeio.FileError, oeio.Error)

    def test_unknown_extension_raises_format_error(self, tmp_path):
        """Unknown file extensions raise FormatError."""
        import oeio

        with pytest.raises(oeio.FormatError, match="unrecognized file extension"):
            oeio.write(str(tmp_path / "bad.xyzzy"))

    def test_format_error_on_read_with_bad_extension(self, tmp_path):
        """Reading a path with unknown extension raises FormatError."""
        import oeio

        with pytest.raises(oeio.FormatError):
            list(oeio.read(str(tmp_path / "bad.xyzzy")))

    def test_missing_file_raises_file_error(self, tmp_path):
        """Reading a nonexistent file raises FileError."""
        import oeio

        missing = tmp_path / "nonexistent.sdf"
        with pytest.raises(oeio.FileError, match="unable to open"):
            list(oeio.read(str(missing)))

    def test_format_error_is_runtime_error(self, tmp_path):
        """FormatError is catchable as RuntimeError (backwards-compat)."""
        import oeio

        with pytest.raises(RuntimeError):
            oeio.write(str(tmp_path / "bad.xyzzy"))


class TestReaderTell:
    """Reader.tell() reports the reader's position in the input."""

    def test_tell_starts_at_zero(self, sdf_file):
        import oeio

        with oeio.read(sdf_file) as reader:
            assert reader.tell() == 0

    def test_tell_reaches_end_of_file(self, sdf_file):
        import os

        import oeio

        positions = []
        with oeio.read(sdf_file) as reader:
            for _ in reader:
                positions.append(reader.tell())
        assert len(positions) == 2
        assert 0 < positions[0] < positions[1] == os.path.getsize(sdf_file)

    def test_tell_is_none_without_position(self, cube_file):
        import oeio

        with oeio.read(cube_file) as reader:
            assert reader.tell() is None

    def test_tell_on_closed_reader_raises(self, sdf_file):
        import oeio

        reader = oeio.read(sdf_file)
        reader.close()
        with pytest.raises(ValueError):
            reader.tell()


class TestExtensionCoverage:
    """Every OEChem extension, in any case, opens through oeio."""

    def test_formats_list_every_oechem_extension(self):
        import oeio

        # Hold the FormatInfo: .extensions is a non-owning view into it.
        info = next(f for f in oeio.formats() if f.name == "OEChem")
        registered = set(info.extensions)
        mmcif = next(f for f in oeio.formats() if f.name == "mmCIF")
        # ".cif" belongs to oeio's mmCIF handler, which hands small-molecule
        # CIF back to OEChem.
        registered |= {e for e in mmcif.extensions if e in (".cif", ".cif.gz")}
        for fmt in range(1, oechem.OEFormat_MAXFORMAT):
            for ext in oechem.OEGetFormatExtension(fmt).split(","):
                assert f".{ext}" in registered
                assert f".{ext}.gz" in registered

    def test_read_sd_extension(self, sdf_file, tmp_path):
        import shutil

        import oeio

        path = tmp_path / "copy.sd"
        shutil.copy(sdf_file, path)
        assert [m.GetTitle() for m in oeio.read(str(path))] == ["ethanol", "benzene"]

    def test_read_uppercase_extension(self, sdf_file, tmp_path):
        import shutil

        import oeio

        path = tmp_path / "COPY.SDF"
        shutil.copy(sdf_file, path)
        assert [m.GetTitle() for m in oeio.read(str(path))] == ["ethanol", "benzene"]

    @pytest.mark.parametrize("name", ["out.rdf", "out.rd", "out.skc", "OUT.RDF.gz"])
    def test_write_read_only_extension_raises_format_error(self, tmp_path, name):
        """OEChem cannot write RDF or ISIS sketch files; nothing is written."""
        import oeio

        path = tmp_path / name
        with pytest.raises(oeio.FormatError):
            oeio.write(str(path))
        assert not path.exists()

    @pytest.mark.parametrize("name", ["in.inchikey", "in.mf", "in.sln", "in.mf.gz"])
    def test_read_write_only_extension_raises_format_error(self, tmp_path, name):
        """OEChem cannot read these formats; they must not parse as SMILES."""
        import oeio

        path = tmp_path / name
        path.write_text("CCO ethanol\n")
        with pytest.raises(oeio.FormatError):
            oeio.read(str(path))

    def test_mmcif_reads_like_cif(self, tmp_path, capfd):
        """A .mmcif copy of an mmCIF file reads like OEChem's own .cif name, quietly."""
        import shutil

        import oeio

        cif = tmp_path / "m.cif"
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, "CCO")
        mol.SetTitle("ethanol")
        ofs = oechem.oemolostream()
        assert ofs.open(str(cif))
        assert ofs.SetFormat(oechem.OEFormat_MMCIF)
        assert oechem.OEWriteMolecule(ofs, mol) == oechem.OEWriteMolReturnCode_Success
        ofs.close()
        expected = [(m.GetTitle(), m.NumAtoms()) for m in oeio.read(str(cif))]
        assert expected == [("ethanol", 3)]

        mmcif = tmp_path / "m.mmcif"
        shutil.copy(cif, mmcif)
        capfd.readouterr()
        assert [(m.GetTitle(), m.NumAtoms()) for m in oeio.read(str(mmcif))] == expected
        assert "Warning" not in capfd.readouterr().err

    @pytest.mark.parametrize("name", ["out.mmcif", "OUT.MMCIF.gz"])
    def test_mmcif_writes_mmcif(self, ethanol_mol, tmp_path, name):
        """Writing .mmcif produces mmCIF, not the SMILES fallback."""
        import oeio

        path = str(tmp_path / name)
        ethanol_mol.SetTitle("ethanol")
        with oeio.write(path) as writer:
            assert writer.append(ethanol_mol)

        ifs = oechem.oemolistream()
        assert ifs.open(path)
        ifs.SetFormat(oechem.OEFormat_MMCIF)
        assert [(m.GetTitle(), m.NumAtoms()) for m in ifs.GetOEGraphMols()] == [("ethanol", 3)]
        assert [(m.GetTitle(), m.NumAtoms()) for m in oeio.read(path)] == [("ethanol", 3)]


def _two_conformer_sdf(path):
    """Two SDF records of one ethanol (same title) followed by methane."""
    ethanol = oechem.OEMol()
    oechem.OESmilesToMol(ethanol, "CCO")
    ethanol.SetTitle("ethanol")
    ethanol.NewConf(ethanol.GetActive())
    methane = oechem.OEGraphMol()
    oechem.OESmilesToMol(methane, "C")
    methane.SetTitle("methane")
    ofs = oechem.oemolostream(str(path))
    oechem.OEWriteMolecule(ofs, ethanol)
    oechem.OEWriteMolecule(ofs, methane)
    ofs.close()
    return str(path)


class TestConfTest:
    """ReaderConfig.conf_test groups consecutive records into conformers."""

    @pytest.mark.parametrize("name", [
        "CONF_TEST_OMEGA", "CONF_TEST_ABSOLUTE", "CONF_TEST_ISOMERIC", "CONF_TEST_ABS_CANONICAL",
    ])
    def test_conf_test_merges_consecutive_records(self, tmp_path, name):
        import oeio

        cfg = oeio.ReaderConfig()
        cfg.conf_test = getattr(oeio, name)
        mols = list(oeio.read(_two_conformer_sdf(tmp_path / "confs.sdf"), cfg))
        assert [(m.GetTitle(), m.NumConfs()) for m in mols] == [("ethanol", 2), ("methane", 1)]

    def test_default_conf_test_keeps_records_separate(self, tmp_path):
        import oeio

        cfg = oeio.ReaderConfig()
        assert cfg.conf_test == oeio.CONF_TEST_DEFAULT == 0
        mols = list(oeio.read(_two_conformer_sdf(tmp_path / "confs.sdf"), cfg))
        assert [m.NumConfs() for m in mols] == [1, 1, 1]

    def test_unknown_conf_test_raises_format_error(self, tmp_path):
        import oeio

        cfg = oeio.ReaderConfig()
        cfg.conf_test = 99
        with pytest.raises(oeio.FormatError):
            oeio.read(_two_conformer_sdf(tmp_path / "confs.sdf"), cfg)
