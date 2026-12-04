"""Identifier syntax recognition and namespace-aware conversion."""

import copy
import csv
import pickle
import warnings

import networkx as nx
import pandas as pd
import pytest

import bonesistools as bt
from bonesistools.resources.ncbi import _identifiers


def write_gene_info(path, *, first_symbol="TP53"):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(
            [
                "#tax_id",
                "GeneID",
                "Symbol",
                "LocusTag",
                "Synonyms",
                "dbXrefs",
                "chromosome",
                "map_location",
                "description",
                "type_of_gene",
                "Symbol_from_nomenclature_authority",
            ]
        )
        rows = [
            [
                "7157",
                first_symbol,
                "TP53",
                "P53",
                "HGNC:HGNC:11998|AllianceGenome:HGNC:11998|MIM:191170|"
                "Ensembl:ENSG00000141510",
                "17",
                "protein-coding",
            ],
            [
                "406991",
                "MIR21",
                "MIR21",
                "MIRN21",
                "HGNC:HGNC:31586|AllianceGenome:HGNC:31586|MIM:611020|"
                "miRBase:MI0000077|Ensembl:ENSG00000284190",
                "17",
                "ncRNA",
            ],
            [
                "28639",
                "TRAV1-1",
                "TRAV1-1",
                "-",
                "HGNC:HGNC:12101|IMGT/GENE-DB:TRAV1-1",
                "14",
                "other",
            ],
            ["101", "TRAP1", "TRAP1", "-", "-", "16", "protein-coding"],
        ]
        for (
            gene_id,
            symbol,
            ncbi_symbol,
            synonyms,
            xrefs,
            chromosome,
            gene_type,
        ) in rows:
            writer.writerow(
                [
                    "9606",
                    gene_id,
                    ncbi_symbol,
                    "-",
                    synonyms,
                    xrefs,
                    chromosome,
                    "-",
                    "-",
                    gene_type,
                    symbol,
                ]
            )
    return path


@pytest.fixture
def identifiers(tmp_path):
    return bt.resources.ncbi.identifiers(
        organism="human", version=write_gene_info(tmp_path / "gene_info.tsv")
    )


@pytest.mark.parametrize(
    ("gene", "expected"),
    [
        ("7157", ("gene_id",)),
        ("1", ("gene_id",)),
        ("999999999999999999999", ("gene_id",)),
        ("191170", ("gene_id",)),
        ("ENSG00000141510", ("ensembl_id",)),
        ("ENSG00000141510.18", ("ensembl_id",)),
        ("ENSG99999999999.2", ("ensembl_id",)),
        ("ENSMUSG99999999999", ("ensembl_id",)),
        ("HGNC:11998", ("HGNC", "AllianceGenome")),
        ("HGNC:999999999", ("HGNC", "AllianceGenome")),
        ("MIM:191170", ("MIM",)),
        ("OMIM:999999", ("MIM",)),
        ("MI0000077", ("miRBase",)),
        ("MI9999999", ("miRBase",)),
        ("miRBase:MI9999999", ("miRBase",)),
        ("TRAV1-1", ("name", "IMGT/GENE-DB")),
        ("IGHV9-99", ("name", "IMGT/GENE-DB")),
        ("TRAP1", ("name",)),
        ("TP53", ("name",)),
        ("p53", ("name",)),
        ("not-a-gene", ("name",)),
        ("AC001.2", ("name",)),
        ("", ()),
        ("  ", ()),
        ("0", ()),
        ("-1", ()),
        ("1.5", ()),
        ("7157.0", ()),
        ("HGNC:xyz", ()),
        ("HGNC:", ()),
        ("MIM:HGNC:11998", ()),
        ("ENSGabc", ()),
        ("ENSG0000014151", ()),
        ("ENSG00000141510.0", ()),
        ("ENST00000269305", ()),
        ("ENSP00000269305", ()),
        ("MIMAT0000076", ()),
        ("NM_000546.6", ()),
        ("unknown:7157", ()),
    ],
)
def test_syntax_is_independent_of_resource_membership(identifiers, gene, expected):
    assert identifiers.detect_identifier_types(gene) == [expected]
    assert set(expected) <= set(identifiers.valid_input_identifier_types)


def test_detection_preserves_mixed_input_order_and_duplicates(identifiers):
    genes = ["TP53", "7157", "HGNC:11998", "ENSG00000141510.18", "TP53"]
    original = genes.copy()
    assert identifiers.detect_identifier_types(*genes) == [
        ("name",),
        ("gene_id",),
        ("HGNC", "AllianceGenome"),
        ("ensembl_id",),
        ("name",),
    ]
    assert genes == original
    assert identifiers.detect_identifier_types() == []
    with pytest.raises(TypeError):
        identifiers.detect_identifier_types(7157)


def test_detection_is_quiet_and_does_not_claim_a_conversion(identifiers):
    identifiers.reset(show_warnings=True)
    with warnings.catch_warnings(record=True) as recorded:
        warnings.simplefilter("always")
        assert identifiers.detect_identifier_types("HGNC:999999999") == [
            ("HGNC", "AllianceGenome")
        ]
        assert identifiers.contains("HGNC:999999999", identifier_type="HGNC") == [False]
    assert not recorded
    with pytest.warns(UserWarning):
        assert identifiers.conversion("HGNC:999999999", input_type="HGNC") is None


@pytest.mark.parametrize("show_warnings", [False, True])
@pytest.mark.parametrize(
    ("gene", "expected"),
    [
        ("p53", "TP53"),
        ("7157", "TP53"),
        ("ENSG00000141510.18", "TP53"),
        ("HGNC:11998", "TP53"),
        ("AllianceGenome:HGNC:11998", "TP53"),
        ("MIM:191170", "TP53"),
        ("OMIM:191170", "TP53"),
        ("MI0000077", "MIR21"),
        ("miRBase:MI0000077", "MIR21"),
        ("TRAV1-1", "TRAV1-1"),
    ],
)
def test_auto_accepts_single_and_equivalent_multiple_types(
    identifiers, gene, expected, show_warnings
):
    identifiers.reset(show_warnings=show_warnings)
    with warnings.catch_warnings(record=True) as recorded:
        warnings.simplefilter("always")
        assert identifiers.conversion(gene, input_type="auto") == expected
        assert identifiers.get_symbol(gene, input_type="auto") == expected
        assert identifiers.contains(gene, identifier_type="auto") == [True]
        assert identifiers.find(gene, identifier_type="auto") == [gene]
    assert not recorded


def test_auto_is_opt_in_and_does_not_reinterpret_bare_numbers_as_database_ids(
    identifiers,
):
    assert "auto" in identifiers.valid_input_identifier_types
    assert "auto" not in identifiers.valid_output_identifier_types
    assert identifiers.conversion("7157") is None
    assert identifiers.conversion("7157", input_type="auto") == "TP53"
    assert identifiers.conversion("11998", input_type="HGNC") == "TP53"
    assert identifiers.conversion("11998", input_type="auto") is None


@pytest.mark.parametrize("gene", ["HGNC:999999999", "not-a-gene", "", "HGNC:xyz"])
def test_auto_unresolved_inputs_follow_missing_value_policy(identifiers, gene):
    assert identifiers.conversion(gene, input_type="auto") is None
    assert identifiers.convert_sequence([gene], input_type="auto") == [gene]
    assert identifiers.convert_sequence(
        [gene], input_type="auto", keep_if_missing=False
    ) == [None]
    assert identifiers.contains(gene, identifier_type="auto") == [False]
    identifiers.reset(show_warnings=True)
    with pytest.warns(UserWarning, match="no .*correspondence"):
        assert identifiers.conversion(gene, input_type="auto") is None


def test_auto_uses_valid_secondary_type_when_first_type_is_unresolved(tmp_path):
    path = write_gene_info(tmp_path / "gene_info.tsv")
    path.write_text(
        path.read_text(encoding="utf-8").replace("HGNC:HGNC:11998|", ""),
        encoding="utf-8",
    )
    identifiers = bt.resources.ncbi.identifiers(organism="human", version=path)
    assert identifiers.detect_identifier_types("HGNC:11998") == [
        ("HGNC", "AllianceGenome")
    ]
    assert identifiers.conversion("HGNC:11998", input_type="HGNC") is None
    with warnings.catch_warnings(record=True) as recorded:
        warnings.simplefilter("always")
        assert identifiers.conversion("HGNC:11998", input_type="auto") == "TP53"
    assert not recorded


@pytest.fixture
def ambiguous_identifiers(tmp_path):
    path = write_gene_info(tmp_path / "gene_info.tsv")
    with path.open("a", encoding="utf-8", newline="") as stream:
        csv.writer(stream, delimiter="\t").writerow(
            [
                "9606",
                "99",
                "OTHER",
                "-",
                "TRAV1-1",
                "AllianceGenome:HGNC:11998|AAA:TRAV1-1|ZZZ:TRAV1-1",
                "1",
                "-",
                "-",
                "protein-coding",
                "OTHER",
            ]
        )
    return bt.resources.ncbi.identifiers(organism="human", version=path)


@pytest.mark.parametrize("show_warnings", [False, True])
@pytest.mark.parametrize(
    ("gene", "expected_id", "namespaces"),
    [
        ("HGNC:11998", "7157", ("HGNC", "AllianceGenome")),
        ("TRAV1-1", "28639", ("name", "AAA", "IMGT/GENE-DB", "ZZZ")),
    ],
)
def test_auto_conflicts_warn_and_choose_first_valid_match_deterministically(
    ambiguous_identifiers, gene, expected_id, namespaces, show_warnings
):
    identifiers = ambiguous_identifiers
    identifiers.reset(show_warnings=show_warnings)
    assert identifiers.detect_identifier_types(gene) == [namespaces]
    with pytest.warns(UserWarning, match="ambiguous identifier") as recorded:
        assert (
            identifiers.conversion(gene, input_type="auto", output_type="gene_id")
            == expected_id
        )
    assert len(recorded) == 1
    message = str(recorded[0].message)
    for namespace in namespaces:
        assert f"{namespace}: NCBI Gene ID" in message
    assert f"using {namespaces[0]}: NCBI Gene ID {expected_id}" in message
    assert "Specify input_type explicitly" in message

    with warnings.catch_warnings(record=True) as recorded_again:
        warnings.simplefilter("always")
        assert identifiers.get_gene_id(gene, input_type="auto") == expected_id
        assert identifiers.contains(gene, identifier_type="auto") == [True]
        identifiers.conversion(gene, input_type="auto", output_type="symbol")
    assert not recorded_again
    for namespace in namespaces:
        assert (
            identifiers.conversion(gene, input_type=namespace, output_type="gene_id")
            is not None
        )


def test_auto_compares_gene_ids_even_when_output_symbols_match(
    ambiguous_identifiers,
):
    identifiers = ambiguous_identifiers
    path = identifiers.ncbi_file
    path.write_text(
        path.read_text(encoding="utf-8").replace("OTHER", "TP53"),
        encoding="utf-8",
    )
    identifiers.reset()
    with pytest.warns(UserWarning, match="ambiguous identifier"):
        assert identifiers.conversion("HGNC:11998", input_type="auto") == "TP53"


def test_auto_shares_cached_resolution_across_outputs_and_queries(
    identifiers, monkeypatch
):
    calls = []
    detect = identifiers._GeneIdentifiers__identifier_type_detector()

    def record(gene):
        calls.append(gene)
        return detect(gene)

    monkeypatch.setattr(identifiers, "_identifier_type_detector", record)
    genes = ["7157", "HGNC:11998", "TRAV1-1", "unknown"] * 100
    identifiers.convert_sequence(genes, input_type="auto")
    identifiers.convert_sequence(genes, input_type="auto", output_type="gene_id")
    identifiers.contains(*genes, identifier_type="auto")
    assert calls == list(dict.fromkeys(genes))


def test_auto_converts_mixed_structured_inputs_without_mutating_them(identifiers):
    genes = ["ENSG00000141510.18", "MI0000077"]
    expected = ["TP53", "MIR21"]
    assert identifiers(genes, input_type="auto") == expected

    frame = pd.DataFrame([[1, 0]], columns=genes)
    assert (
        identifiers(frame, axis="columns", input_type="auto").columns.tolist()
        == expected
    )
    assert frame.columns.tolist() == genes

    graph = nx.DiGraph([(genes[0], genes[1])])
    assert set(identifiers(graph, input_type="auto").edges) == {tuple(expected)}
    assert set(graph.edges) == {tuple(genes)}

    interactions = [(genes[0], genes[1], {"sign": 1})]
    assert identifiers(interactions, input_type="auto") == [
        (expected[0], expected[1], {"sign": 1})
    ]
    assert interactions == [(genes[0], genes[1], {"sign": 1})]

    hypercube = bt.logic.ba.Hypercube(dict(zip(genes, [1, 0])))
    assert identifiers(hypercube, input_type="auto") == dict(zip(expected, [1, 0]))
    assert list(hypercube) == genes

    network = bt.logic.bn.BooleanNetwork({genes[0]: genes[1], genes[1]: genes[0]})
    converted = identifiers(network, input_type="auto", copy=True)
    assert set(converted) == set(expected)
    assert str(converted["TP53"]) == "MIR21"
    assert str(converted["MIR21"]) == "TP53"
    assert set(network) == set(genes)


@pytest.mark.parametrize("show_warnings", [False, True])
@pytest.mark.parametrize(
    ("namespace", "values"),
    [
        (
            "auto",
            ["7157", "HGNC:11998", "OMIM:191170", "ENSG00000141510.18", "p53"],
        ),
        ("HGNC", ["HGNC:11998", "11998"]),
        ("MIM", ["191170", "MIM:191170", "OMIM:191170"]),
        ("AllianceGenome", ["HGNC:11998", "11998", "AllianceGenome:HGNC:11998"]),
        ("ensembl_id", ["ENSG00000141510", "ENSG00000141510.18"]),
        ("miRBase", ["MI0000077", "miRBase:MI0000077"]),
        ("IMGT/GENE-DB", ["TRAV1-1", "IMGT/GENE-DB:TRAV1-1"]),
    ],
)
def test_all_queries_and_conversions_accept_equivalent_forms(
    identifiers, namespace, values, show_warnings
):
    identifiers.reset(show_warnings=show_warnings)
    original = values.copy()
    canonical = values[0]
    for output_type in identifiers.valid_output_identifier_types:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            expected = identifiers.conversion(
                canonical, input_type=namespace, output_type=output_type
            )
        for value in values:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                assert (
                    identifiers.conversion(
                        value, input_type=namespace, output_type=output_type
                    )
                    == expected
                )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            assert identifiers.convert_sequence(
                values,
                input_type=namespace,
                output_type=output_type,
                keep_if_missing=False,
            ) == [expected] * len(values)
    assert identifiers.contains(*values, identifier_type=namespace) == [True] * len(
        values
    )
    assert identifiers.find(*values, identifier_type=namespace) == values
    for value in values:
        assert identifiers.get_gene_id(value, input_type=namespace) is not None
    assert values == original


@pytest.mark.parametrize(
    ("namespace", "gene"),
    [
        ("HGNC", "MIM:11998"),
        ("HGNC", "HGNC:HGNC:11998"),
        ("HGNC", "HGNC:191170"),
        ("MIM", "HGNC:191170"),
        ("MIM", "MIM:OMIM:191170"),
        ("ensembl_id", "ENSG00000141510.bad"),
        ("ensembl_id", "ENSG00000141510.0"),
        ("ensembl_id", "ENSMUSG00000059552.1"),
    ],
)
def test_lookup_does_not_strip_unrelated_prefixes_or_invalid_versions(
    identifiers, namespace, gene
):
    assert identifiers.conversion(gene, input_type=namespace) is None
    assert identifiers.contains(gene, identifier_type=namespace) == [False]


def test_structured_objects_share_normalization_without_mutating_input(identifiers):
    names = ["HGNC:11998", "31586"]
    frame = pd.DataFrame([[1, 0]], columns=names)
    converted_frame = identifiers.convert_dataframe(
        frame, axis="columns", input_type="HGNC", output_type="gene_id"
    )
    assert converted_frame.columns.tolist() == ["7157", "406991"]
    assert frame.columns.tolist() == names

    graph = nx.DiGraph([(names[0], names[1])])
    converted_graph = identifiers.convert_graph(
        graph, input_type="HGNC", output_type="gene_id"
    )
    assert set(converted_graph.edges) == {("7157", "406991")}
    assert set(graph.edges) == {(names[0], names[1])}

    interactions = [(names[0], names[1], {"sign": 1})]
    assert identifiers.convert_interaction_list(
        interactions, input_type="HGNC", output_type="gene_id"
    ) == [("7157", "406991", {"sign": 1})]
    assert interactions == [(names[0], names[1], {"sign": 1})]


def test_conflicting_prefix_variants_are_not_arbitrarily_resolved(tmp_path):
    path = tmp_path / "ambiguous.tsv"
    path.write_text(
        "#tax_id\tGeneID\tSymbol\tLocusTag\tSynonyms\tdbXrefs\tchromosome\t"
        "map_location\tdescription\ttype_of_gene\tSymbol_from_nomenclature_authority\n"
        "9606\t1\tA\t-\t-\tHGNC:HGNC:42\t1\t-\t-\tother\tA\n"
        "9606\t2\tB\t-\t-\tHGNC:42\t1\t-\t-\tother\tB\n",
        encoding="utf-8",
    )
    identifiers = bt.resources.ncbi.identifiers(organism="human", version=path)
    for gene in ("42", "HGNC:42"):
        with pytest.raises(ValueError, match="ambiguous"):
            identifiers.conversion(gene, input_type="HGNC")
        with pytest.raises(ValueError, match="ambiguous"):
            identifiers.contains(gene, identifier_type="HGNC")
    with pytest.warns(UserWarning, match="HGNC: NCBI Gene ID 1, HGNC: NCBI Gene ID 2"):
        assert (
            identifiers.conversion("HGNC:42", input_type="auto", output_type="gene_id")
            == "1"
        )


def test_hash_indexes_and_converter_functions_are_reused(identifiers, monkeypatch):
    calls = []
    original = _identifiers._database_input_forms

    def record(gene, database):
        calls.append((gene, database))
        return original(gene, database)

    monkeypatch.setattr(_identifiers, "_database_input_forms", record)
    assert identifiers.conversion("11998", input_type="HGNC") == "TP53"
    indexed = len(calls)
    assert indexed > 0
    assert (
        identifiers.convert_sequence(["11998", "HGNC:11998"] * 100, input_type="HGNC")
        == ["TP53"] * 200
    )
    assert identifiers.contains("11998", identifier_type="HGNC") == [True]
    assert len(calls) == indexed


def test_reset_replaces_cached_lookups_and_outputs(identifiers, tmp_path):
    assert identifiers.conversion("11998", input_type="HGNC") == "TP53"
    assert identifiers.conversion("HGNC:11998", input_type="auto") == "TP53"
    other = write_gene_info(tmp_path / "changed.tsv", first_symbol="CHANGED")
    identifiers.reset(version=other)
    assert identifiers.conversion("11998", input_type="HGNC") == "CHANGED"
    assert identifiers.conversion("HGNC:11998", input_type="HGNC") == "CHANGED"
    assert identifiers.conversion("HGNC:11998", input_type="auto") == "CHANGED"


def test_reset_replaces_auto_detection_and_cached_missing_values(identifiers, tmp_path):
    assert identifiers.detect_identifier_types("Other:example") == [()]
    assert identifiers.conversion("Other:example", input_type="auto") is None
    path = write_gene_info(tmp_path / "changed.tsv")
    path.write_text(
        path.read_text(encoding="utf-8").replace(
            "HGNC:HGNC:11998|", "Other:example|HGNC:HGNC:11998|"
        ),
        encoding="utf-8",
    )
    identifiers.reset(version=path)
    assert identifiers.detect_identifier_types("Other:example") == [("Other",)]
    assert identifiers.conversion("Other:example", input_type="auto") == "TP53"


def test_failed_reset_restores_cached_lookups(identifiers, tmp_path, monkeypatch):
    assert identifiers.conversion("11998", input_type="HGNC") == "TP53"
    assert identifiers.conversion("HGNC:11998", input_type="auto") == "TP53"
    initialize = _identifiers.GeneIdentifiers._initialize_mappings

    def fail_after_loading(self, show_warnings):
        initialize(self, show_warnings)
        raise RuntimeError("failed initialization")

    monkeypatch.setattr(
        _identifiers.GeneIdentifiers, "_initialize_mappings", fail_after_loading
    )
    with pytest.raises(RuntimeError):
        identifiers.reset(
            version=write_gene_info(tmp_path / "changed.tsv", first_symbol="CHANGED")
        )
    assert identifiers.conversion("11998", input_type="HGNC") == "TP53"
    assert identifiers.conversion("HGNC:11998", input_type="auto") == "TP53"


def test_populated_caches_do_not_prevent_pickling_or_deep_copy(identifiers):
    identifiers.conversion("11998", input_type="HGNC")
    identifiers.convert_sequence(["TP53", "MIR21"])
    identifiers.conversion("HGNC:11998", input_type="auto")
    for restored in (
        pickle.loads(pickle.dumps(identifiers)),
        copy.deepcopy(identifiers),
    ):
        assert restored.conversion("11998", input_type="HGNC") == "TP53"
        assert restored.conversion("MI0000077", input_type="miRBase") == "MIR21"
        assert restored.conversion("HGNC:11998", input_type="auto") == "TP53"
