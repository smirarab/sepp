"""Check tree behavior against outputs from SEPP before the rewrite.

The outputs were recorded from master at e1e5dc6.
"""

import builtins
import gzip
import hashlib
import io
import json
from pathlib import Path
from types import SimpleNamespace

from dendropy import Edge, Tree
import pytest

from sepp.tree import PhylogeneticTree, is_valid_tree


DATA_DIR = Path(__file__).resolve().parent / "data"
REPO_ROOT = DATA_DIR.parents[2]
TREE_DATA_DIR = DATA_DIR / "regression" / "tree"
LEAF_COUNT = "_leaf_count"


def load_reference(path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        return json.load(stream)


FUNCTIONS = load_reference(TREE_DATA_DIR / "functions.json.gz")
VALIDATION = FUNCTIONS["is_valid_tree"]
TREE_CASES = {name: record for name, record in FUNCTIONS.items()
              if name != "is_valid_tree"}
DECOMPOSITIONS = {
    path.name.removesuffix(".json.gz"): load_reference(path)
    for path in sorted((TREE_DATA_DIR / "decompositions").glob("*.json.gz"))
}
SINGLE_LEAF = load_reference(TREE_DATA_DIR / "single_leaf.json.gz")


def load_base(fixture):
    with (REPO_ROOT / TREE_CASES[fixture]["fixture"]).open(
        encoding="utf-8"
    ) as stream:
        tree = Tree.get_from_stream(stream, schema="newick",
                                    preserve_underscores=True)
    base = PhylogeneticTree(tree)
    tree.resolve_polytomies()
    base.lable_edges()
    return base


def prepared_tree(fixture, *, deroot=True):
    tree = PhylogeneticTree(Tree(load_base(fixture).den_tree))
    if deroot:
        tree.den_tree.deroot()
    return tree


def newick(tree):
    return tree.den_tree.as_string(
        schema="newick", suppress_rooting=True,
        suppress_internal_node_labels=True,
    ).strip()


def postorder_labels(tree):
    return [edge.label for edge in tree.den_tree.postorder_edge_iter()]


def edge_descriptor(edge):
    if edge is None:
        return None
    labels = sorted(leaf.taxon.label for leaf in edge.head_node.leaf_iter())
    encoded = json.dumps(labels, ensure_ascii=True,
                         separators=(",", ":")).encode("ascii")
    return {
        "label": edge.label,
        "n_below": len(labels),
        "head_leaves": labels if len(labels) <= 32 else None,
        "head_leaves_sha256": hashlib.sha256(encoded).hexdigest(),
    }


def cache_summary(tree):
    counts = [
        (getattr(edge, LEAF_COUNT), sum(1 for _ in edge.head_node.leaf_iter()))
        for edge in tree.den_tree.postorder_edge_iter()
        if hasattr(edge, LEAF_COUNT)
    ]
    return {
        "edges_with_cache": len(counts),
        "wrong": sum(cached != actual for cached, actual in counts),
    }


def function_cases(section, *leading):
    return [
        pytest.param(*leading, fixture, case, expected,
                     id="-".join((*leading, fixture, case)))
        for fixture, record in TREE_CASES.items()
        for case, expected in record[section].items()
    ]


@pytest.mark.parametrize("fixture, case, expected", function_cases("init"))
def test_tree_init(fixture, case, expected):
    if case == "non_tree_argument":
        with pytest.raises(AssertionError):
            PhylogeneticTree("not a tree")
        return

    source = Tree(load_base(fixture).den_tree)
    map_names = case == "map_internal_node_names=True"
    before = source.seed_node.edge.length
    tree = PhylogeneticTree(source, map_internal_node_names=map_names)
    assert {
        "same_tree_object": tree.den_tree is source,
        "n_leaves": tree.n_leaves,
        "root_edge_tail_is_none": source.seed_node.edge.tail_node is None,
        "root_edge_length": source.seed_node.edge.length,
        "source_root_edge_length_before": before,
        "namemap_is_none": tree._namemap is None,
    } == expected
    assert (tree.rename_script() is None) is (not map_names)


def test_tree_init_clears_existing_root_length():
    source = Tree.get(data="(a,b):3;", schema="newick")
    assert source.seed_node.edge.length == 3
    tree = PhylogeneticTree(source)
    assert tree.den_tree.seed_node.edge.length is None


@pytest.mark.parametrize("fixture", TREE_CASES)
def test_count_and_ordered_leaf_names(fixture):
    tree = prepared_tree(fixture)
    record = TREE_CASES[fixture]
    assert tree.count_leaves() == record["count_leaves"]
    assert tree.leaf_node_names() == record["leaf_node_names"]


@pytest.mark.parametrize("fixture", TREE_CASES)
def test_calc_splits(fixture):
    tree = prepared_tree(fixture)
    tree.calc_splits()
    summary = cache_summary(tree)
    assert summary["wrong"] == 0
    assert summary["edges_with_cache"] == sum(
        1 for _ in tree.den_tree.postorder_edge_iter()
    )
    summary["root_edge_count"] = getattr(tree.den_tree.seed_node.edge,
                                         LEAF_COUNT)
    assert summary == TREE_CASES[fixture]["calc_splits"]


@pytest.mark.parametrize(
    "method, fixture, case, expected",
    function_cases("get_centroid_edge", "get_centroid_edge")
    + function_cases("get_longest_edge", "get_longest_edge"),
)
def test_select_edge(method, fixture, case, expected):
    tree = prepared_tree(fixture)
    threshold, _, preparation = case.removeprefix("minSize=").partition(",")
    min_size = None if threshold == "None" else json.loads(threshold)
    if preparation == "after_calc_splits":
        tree.calc_splits()
    select_edge = getattr(tree, method)
    if "exception" in expected:
        with pytest.raises(getattr(builtins, expected["exception"]["type"])):
            select_edge(min_size)
    else:
        assert edge_descriptor(select_edge(min_size)) == expected["edge"]


@pytest.mark.parametrize("case", SINGLE_LEAF["cases"])
def test_centroid_on_one_leaf(case):
    source = Tree.get_from_stream(io.StringIO(SINGLE_LEAF["newick"]),
                                  schema="newick", preserve_underscores=True)
    tree = PhylogeneticTree(source)
    reference = SINGLE_LEAF["environments"]["python-3.12.16_dendropy-4.6.0"]
    assert SINGLE_LEAF["environments_identical"]
    leaves = source.leaf_nodes()
    assert {
        "leaf_nodes": len(leaves),
        "leaf_taxon_labels": [leaf.taxon.label for leaf in leaves],
        "n_leaves": tree.n_leaves,
        "root_children": len(source.seed_node.child_nodes()),
        "root_is_leaf": source.seed_node.is_leaf(),
    } == reference["tree"]
    if case == "after_calc_splits":
        tree.calc_splits()
    expected = reference["cases"][case]
    if "exception_class" in expected:
        assert expected["raised_by"] == "get_centroid_edge"
        with pytest.raises(getattr(builtins, expected["exception_class"])):
            tree.get_centroid_edge(1)
    else:
        returned = tree.get_centroid_edge(1)
        assert edge_descriptor(returned) == expected["returned"]


@pytest.mark.parametrize("fixture, case, expected",
                         function_cases("get_breaking_edge"))
def test_breaking_edge(fixture, case, expected):
    preparation, option, threshold = case.split(",")
    option = option.removeprefix("option=")
    min_size = int(threshold.removeprefix("minSize="))
    tree = prepared_tree(fixture, deroot=preparation == "prepared")
    if "root_children" in expected:
        assert len(tree.den_tree.seed_node.child_nodes()) == (
            expected["root_children"]
        )
    if "exception" in expected:
        exception_type = getattr(builtins, expected["exception"]["type"])
        with pytest.raises(exception_type) as error:
            tree.get_breaking_edge(option, min_size)
        if exception_type is ValueError:
            assert option in str(error.value)
    else:
        assert edge_descriptor(tree.get_breaking_edge(option, min_size)) == (
            expected["edge"]
        )


def select_cut_edge(tree, edge_case):
    root = tree.den_tree.seed_node
    if edge_case == "centroid_edge_min1":
        return tree.get_centroid_edge(1)
    if edge_case == "longest_edge_min_none":
        return tree.get_longest_edge(None)
    if edge_case == "first_root_child_edge":
        return root.child_nodes()[0].edge
    if edge_case == "last_root_child_edge":
        return root.child_nodes()[-1].edge
    edges = list(tree.den_tree.postorder_edge_iter())
    if edge_case == "first_leaf_edge":
        return edges[0]
    below_root = [
        edge for edge in edges
        if edge.tail_node is not None and edge.tail_node is not root
        and not edge.head_node.is_leaf()
    ]
    if edge_case == "first_internal_edge_below_a_root_child":
        return below_root[0]
    assert edge_case == "middle_internal_edge_below_a_root_child"
    return below_root[len(below_root) // 2]


def cut_tree_summary(tree):
    cache = cache_summary(tree)
    assert cache["wrong"] == 0
    return {
        "n_leaves": tree.n_leaves,
        "root_children": len(tree.den_tree.seed_node.child_nodes()),
        "newick": newick(tree),
        "edge_labels_postorder": postorder_labels(tree),
        "cache": cache,
    }


@pytest.mark.parametrize("fixture, case, expected",
                         function_cases("bipartition_by_edge"))
def test_bipartition(fixture, case, expected):
    tree = prepared_tree(fixture)
    edge_case, cache_setup = case.split(",")
    if cache_setup == "with_cache":
        tree.calc_splits()
    assert (cache_setup == "with_cache") is expected["with_cache"]
    edge = select_cut_edge(tree, edge_case)
    assert edge_descriptor(edge) == expected["edge"]
    assert list(tree.den_tree.postorder_edge_iter()).index(edge) == (
        expected["edge_postorder_index"]
    )
    assert (edge.tail_node is tree.den_tree.seed_node) is (
        expected["tail_is_root"]
    )
    if "exception" in expected:
        with pytest.raises(getattr(builtins, expected["exception"]["type"])):
            tree.bipartition_by_edge(edge)
    else:
        leaf_count = tree.n_leaves
        below, remainder = tree.bipartition_by_edge(edge)
        conserved_leaves = below.n_leaves + remainder.n_leaves == leaf_count
        assert conserved_leaves
        assert {
            "t1": cut_tree_summary(below),
            "t2": cut_tree_summary(remainder),
            "n1_plus_n2_equals_n": conserved_leaves,
        } == expected["result"]


@pytest.mark.parametrize("case", ("root_edge", "no_head", "mismatched_parent"))
def test_bipartition_rejects_invalid_edge(case):
    tree = PhylogeneticTree(Tree.get(data="(a,b,c);", schema="newick"))
    root = tree.den_tree.seed_node
    if case == "root_edge":
        edge = root.edge
    elif case == "no_head":
        edge = Edge()
    else:
        first, second, _ = root.child_nodes()
        edge = SimpleNamespace(head_node=first, tail_node=second)
    with pytest.raises(AssertionError):
        tree.bipartition_by_edge(edge)


def populate_children(tree, parent, children):
    for item in children:
        child = parent.new_child()
        if isinstance(item, str):
            child.taxon = tree.taxon_namespace.require_taxon(label=item)
        else:
            populate_children(tree, child, item)


@pytest.mark.parametrize("case", VALIDATION)
def test_is_valid_tree(case):
    record = VALIDATION[case]
    shape = record["input"]
    tree = Tree(is_rooted=shape["is_rooted"])
    populate_children(tree, tree.seed_node, shape["root_children"])
    assert tree.is_rooted is shape["observed_is_rooted"]
    assert len(tree.seed_node.child_nodes()) == (
        shape["observed_root_child_count"]
    )
    if "exception" in record:
        with pytest.raises(AssertionError):
            is_valid_tree(tree)
    else:
        assert is_valid_tree(tree) is record["value"]


@pytest.mark.parametrize("fixture, combination", [
    pytest.param(fixture, combination, id=f"{fixture}-{combination}")
    for fixture, record in DECOMPOSITIONS.items()
    for combination in record["combinations"]
])
def test_decomposition(fixture, combination):
    record = DECOMPOSITIONS[fixture]
    case = record["combinations"][combination]
    base = load_base(fixture)
    tree = PhylogeneticTree(Tree(base.den_tree))
    assert tree.n_leaves == record["n_leaves"]
    subsets = tree.decompose_tree(
        case["maxSize"], strategy=case["strategy"], minSize=case["minSize"],
        tree_map={}, pdistance=1, decomp_strategy=case["decomp_strategy"],
        distances=None, maxDiam=None,
    )
    assert len(subsets) == case["n_subsets"]
    ordered = sorted(subsets.items())
    assert [len(subtree.leaf_node_names()) for _, subtree in ordered] == (
        case["sizes"]
    )
    assert [
        {
            "key": key,
            "leaf_node_names": subtree.leaf_node_names(),
            "newick": newick(subtree),
            "edge_labels_postorder": postorder_labels(subtree),
        }
        for key, subtree in ordered
    ] == case["subsets"]
