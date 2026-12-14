# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2012-2026, Siavash Mirarab, Nam Nguyen, Tandy Warnow,
# and the SEPP contributors

from dendropy import Tree, Taxon, treecalc
from dendropy.datamodel import treemodel
from sepp import get_logger, sort_by_value
from sepp.alignment import get_pdistance
from sepp.decompose_tree import decompose_by_diameter


try:
    from StringIO import StringIO
except ImportError:
    from io import StringIO

import copy
import string
import random
import re

_LOG = get_logger(__name__)


class PhylogeneticTree(object):
    """Data structure to store phylogenetic tree, wrapping dendropy.Tree."""
    def __init__(self, dendropy_tree, map_internal_node_names=True):
        assert isinstance(dendropy_tree, Tree)
        self._tree = dendropy_tree
        self.n_leaves = self.count_leaves()
        root_edge = dendropy_tree.seed_node.edge
        root_edge.tail_node = None
        root_edge.length = None
        self._namemap = None
        self._revscript = None
        if map_internal_node_names:
            self.map_seq_names()

    def map_seq_names(self):
        i = 1
        tag = ''.join(random.choice(string.ascii_letters)
                      for letter in range(8))
        self._namemap = dict()
        revnamemap = dict()
        for n in self._tree.internal_nodes():
            if n.label:
                l1 = '%sN%06d%s' % (tag, i, re.sub(
                    r"[%s]" % string.punctuation.replace("_", " "),
                    repl="_", string=n.label))
                self._namemap[n] = l1
                revnamemap[l1] = n.label
                i = i + 1
        self._revscript = '''import ast, re, string, sys
revnamemap = ast.literal_eval("%s")
def relabel_newick(newick_string):
    pattern = re.compile("(%sN[^(,:)<>]+)")
    invalidChars = set(string.punctuation).union(set(string.whitespace))
    def replace_func(m):
        repl = m.group(1)
        if m.group(1) in revnamemap:
            repl = revnamemap[m.group(1)]
            if any(char in invalidChars for char in repl):
                repl = "'%%s'" %%repl
        else:
            repl = m.group(1)

        return repl
    t = pattern.sub(replace_func,newick_string)
    return t
for l2 in sys.stdin.readlines():
        sys.stdout.write(relabel_newick(l2))''' % (str(revnamemap), tag)
        # _LOG.info("Use this code to map back internal nodes::\n %s" %
        #  str(self._revscript))

    def rename_script(self):
        return self._revscript

    def write_newick_node(self, node, out):
        child_nodes = node.child_nodes()
        if child_nodes:
            out.write('(')
            f_child = child_nodes[0]
            for child in child_nodes:
                if child is not f_child:
                    out.write(',')
                self.write_newick_node(child, out)
            out.write(')')

        if node.is_leaf() or not self._namemap:
            out.write("%s" % node._get_node_token())
        elif node in self._namemap:
            out.write("%s" % self._namemap[node])
        e = node.edge
        if e:
            sel = e.length
            if sel is not None:
                s = ""
                try:
                    s = float(sel)
                    s = str(s)
                except ValueError:
                    s = str(sel)
                if s:
                    out.write(":%s[%s]" % (s, e.label))

    def get_tree(self):
        return self._tree
    den_tree = property(get_tree)

    def count_leaves(self):
        return len(self._tree.leaf_nodes())

    def calc_splits(self):
        for edge in self._tree.postorder_edge_iter():
            head = edge.head_node
            if head.is_leaf():
                edge._leaf_count = 1
            else:
                edge._leaf_count = sum(
                    child.edge._leaf_count for child in head.child_node_iter()
                )

    def get_clade_edge(self, minSize):
        root = self._tree.seed_node
        # should only be 2 children, but in unlikely event that clade-based
        # decomp results in 1 child, then we should handle in some way
        root_children = root.child_nodes()
        assert len(root_children) == 2

        # Always break first child edge
        clade_edge = root.child_nodes()[0].edge
        assert clade_edge is not None
        return clade_edge

    def get_centroid_edge(self, minSize):
        root = self._tree.seed_node
        root_edge = root.edge
        children = root.child_nodes()
        if children and not hasattr(children[0].edge, '_leaf_count'):
            self.calc_splits()
        total = root_edge._leaf_count
        if total <= minSize:
            return None

        half = total / 2
        best_edge = None
        best_score = total
        for edge in self._tree.postorder_edge_iter():
            if edge is root_edge:
                continue
            below = edge._leaf_count
            if below < minSize or self.n_leaves - below < minSize:
                continue
            score = abs(half - below)
            if score < best_score:
                best_edge = edge
                best_score = score
        return best_edge

    def get_longest_edge(self, minSize):
        root_edge = self._tree.seed_node.edge
        best_edge = None
        best_length = -1.0
        for edge in self._tree.postorder_edge_iter():
            length = edge.length
            if edge is root_edge or length is None:
                continue
            if minSize is not None:
                below = sum(1 for _ in edge.head_node.leaf_iter())
                if below < minSize or self.n_leaves - below < minSize:
                    continue
            if length > best_length:
                best_edge = edge
                best_length = length
        assert best_edge is not None
        return best_edge

    def get_breaking_edge(self, option, minSize):
        strategy = option.lower()
        if strategy == 'centroid':
            return self.get_centroid_edge(minSize)
        if strategy == 'longest':
            return self.get_longest_edge(minSize)
        if strategy == 'clade':
            return self.get_clade_edge(minSize)
        raise ValueError(f'Unknown breaking strategy {option!r}')

    def bipartition_by_root(self):
        if (self.n_leaves == 1):
            return (None, None, None)
        root = self._tree.seed_node
        t1_root = root._child_nodes[0]
        t = self._tree
        t.prune_subtree(t1_root, update_splits=True, delete_outdegree_one=True)
        t1 = PhylogeneticTree(t)
        t2 = PhylogeneticTree(Tree(t1_root))
        # Reroot if there's more than node left
        if (t2.n_leaves > 1):
            t2._tree.reroot_at_node(t1_root)
        return t1, t2, root

    def bipartition_by_edge(self, e):
        head, parent = e.head_node, e.tail_node
        assert head is not None and parent is not None
        assert head.parent_node is parent
        is_valid_tree(self._tree)

        grandparent = parent.parent_node
        has_cache = hasattr(e, '_leaf_count')
        parent.remove_child(head, suppress_unifurcations=True)
        head.edge.length = None
        head.parent_node = None
        convert_to_root_polytomy = getattr(
            head, '_convert_node_to_root_polytomy', None
        )
        if convert_to_root_polytomy is None:
            treemodel._convert_node_to_root_polytomy(head)
        else:
            convert_to_root_polytomy()
        below = PhylogeneticTree(Tree(seed_node=head))

        # Walk from the nearest surviving ancestor to update cached counts.
        remainder_root = parent
        if grandparent is not None and parent.parent_node is not grandparent:
            remainder_root = grandparent
        for ancestor in remainder_root.ancestor_iter(inclusive=True):
            if has_cache:
                ancestor.edge._leaf_count -= below.n_leaves
            remainder_root = ancestor
        remainder = PhylogeneticTree(Tree(seed_node=remainder_root))

        is_valid_tree(below.den_tree)
        is_valid_tree(remainder.den_tree)
        return below, remainder

    def leaf_node_names(self):
        return [leaf.taxon.label for leaf in self._tree.leaf_nodes()]

    def compose_newick(self, labels=False):
        if not labels:
            return self._tree.as_string(
                schema="newick", suppress_rooting=True,
                suppress_internal_node_labels=not labels)
        else:
            stringIO = StringIO()
            self.write_newick_node(self._tree.seed_node, stringIO)
            ret = stringIO.getvalue()
            stringIO.close()
            return ret

    def write_newick_to_path(self, path):
        tree_handle = open(path, "w")
        tree_handle.write(self.compose_newick())
        tree_handle.write("")
        tree_handle.close()

    def get_subtree(self, taxa):
        if len(taxa) == 0:
            return None
        tree = Tree(self._tree)
        if isinstance(taxa[0], str):
            tree.prune_taxa_with_labels(taxa)
        elif isinstance(taxa[0], Taxon):
            tree.prune_taxa(taxa)
        return PhylogeneticTree(tree)

    def bisect_tree(self, breaking_edge_style='centroid', minSize=None):
        """Partition 'tree' into two parts
        """
        snl = self.n_leaves
        if (breaking_edge_style != 'clade'):
            e = self.get_breaking_edge(breaking_edge_style, minSize)
            if (e is None):
                return None, None, None
            _LOG.debug("breaking_edge length = %s, %s" % (
                e.length, breaking_edge_style))
            tree1, tree2 = self.bipartition_by_edge(e)
        else:
            tree1, tree2, e = self.bipartition_by_root()

        _LOG.debug("Tree 1 has %s nodes, tree 2 has %s nodes" % (
            tree1.n_leaves, tree2.n_leaves))
        assert snl == tree1.n_leaves + tree2.n_leaves
        return tree1, tree2, e

#    def decompose_tree(self, maxSize, strategy, minSize = None, tree_map={},
#                       decomp_strategy='normal', pdistance=1, distances=None):
    def decompose_tree(self, maxSize, strategy, minSize=None, tree_map={},
                       decomp_strategy='normal', pdistance=1, distances=None,
                       maxDiam=None):
        """
        This function decomposes the tree until all subtrees are smaller than
        the max size, but does not decompose below min size.
        Two possible decompositions strategies can used: "centroid" and
        "longest".
        Returns a map containing the subtrees, in an ordered fashion.

        SIDE EFFECT: deroots the tree (TODO: necessary?)
        """
        # uym2 added #
        if (decomp_strategy in ["midpoint", "centroid"]):
            T = decompose_by_diameter(
                self._tree, strategy=decomp_strategy, max_size=maxSize,
                max_diam=maxDiam, min_size=minSize)
            for i, t in enumerate(T):
                tree_map[i] = PhylogeneticTree(t)
            return tree_map
        ##############

        # Don't deroot if doing clade-based decomposition
        if (strategy != 'clade'):
            self._tree.deroot()
        else:
            # If doing clade-based decomp and it's not rooted, root it!
            if self._tree.is_rooted is False:
                self._tree.reroot_at_midpoint()

        if (
            (decomp_strategy == 'hierarchical') and
            (self.count_leaves() > maxSize)
           ):
            tree_map[len(tree_map)] = copy.deepcopy(self)
        if (
            (self.count_leaves() > maxSize) or
            ((pdistance != 1) and
             (get_pdistance(distances, self.leaf_node_names()) > pdistance))
           ):
            (t1, t2, e) = self.bisect_tree(strategy, minSize)
            if e is not None:
                t1.decompose_tree(maxSize, strategy, minSize, tree_map,
                                  decomp_strategy, pdistance, distances)
                t2.decompose_tree(maxSize, strategy, minSize, tree_map,
                                  decomp_strategy, pdistance, distances)
            else:
                tree_map[len(tree_map)] = self
                _LOG.warning(
                    ("It was not possible to break-down the following tree "
                     "according to given subset sizes: %d , %d:\n %s") % (
                     minSize, maxSize, self._tree))
        else:
            tree_map[len(tree_map)] = self
        return tree_map

    def lable_edges(self):
        en = 0
        for e in self._tree.postorder_edge_iter():
            e.label = en
            en += 1

    '''
    Returns a given number of taxa that are closest to a given leaf
    '''
    def branchOut(self, centerTaxon, subsetSize, **kwargs):
        dist = {}
        pdm = treecalc.PatristicDistanceMatrix(self.den_tree)
        for i, s in enumerate(self.den_tree.taxon_set):  # @UnusedVariable
            if "filterTaxon" in kwargs:
                if not kwargs["filterTaxon"](s):
                    continue
            dist[s.label] = pdm(centerTaxon, s)
        incircle = sort_by_value(dist)[0:subsetSize]
        return [node[0] for node in incircle]


def is_valid_tree(t):
    if not t.is_rooted:
        children = t.seed_node.child_nodes()
        if 0 < len(children) <= 2:
            assert children[0].is_leaf()
    return True
