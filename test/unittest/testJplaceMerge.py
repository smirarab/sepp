"""Tests for sepp.jplace_merge, which merges pplacer's jplace files into
SEPP's placement output. It replaces tools/merge/seppJsonMerger.jar; the
reference outputs in data/jplace_merge/ were made with that jar (see the
README there).
"""
import json
import os
import re
import subprocess
import sys
import tempfile
import unittest

from sepp import jplace_merge
from sepp.filemgr import get_data_path

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))

ALPHA13_FIELDS = ['edge_num', 'likelihood', 'like_weight_ratio',
                  'distal_length', 'pendant_length']
ALPHA17_FIELDS = ['distal_length', 'edge_num', 'like_weight_ratio',
                  'likelihood', 'pendant_length']

# A full tree in SEPP's dialect: each edge is ":<length>[<SEPP label>]".
MAIN = '((A:0.1[0],B:0.2[1]):0.3[2],C:0.4[3],(D:0.5[4],E:0.6[5]):0.7[6]);'
# pplacer's numbering of the same tree, written from another node order.
# Edge 7 is the jplace tree's root edge.
JPLACE_TREE = ('((E:0.6{0},D:0.5{1}):0.7{2},(B:0.2{3},A:0.1{4}):0.3{5},'
               'C:0.4{6}){7};')
JPLACE_TO_LABEL = {0: 5, 1: 4, 2: 6, 3: 1, 4: 0, 5: 2, 6: 3}

REFERENCES = {
    'tempmerge': 'jplace_merge/tempmerge.expected.json',
    'empty': 'jplace_merge/empty.expected.json',
    'tiny-alpha13': 'jplace_merge/tiny-alpha13/expected.json',
    'tiny-alpha17': 'jplace_merge/tiny-alpha17/expected.json',
}


def row(fields, **values):
    return [values[field] for field in fields]


def jplace(tree, placements, fields=ALPHA13_FIELDS):
    return {'tree': tree, 'placements': placements,
            'metadata': {'invocation': 'test'}, 'version': 3,
            'fields': fields}


def placement_on(edges, fields=ALPHA13_FIELDS, name='q1'):
    """One placement with a row on each jplace edge in ``edges``. Its
    numbers are exact in float32, so rounding leaves them unchanged."""
    return {'p': [row(fields, edge_num=edge, likelihood=-1000.5,
                      like_weight_ratio=0.5, distal_length=0.0625,
                      pendant_length=0.125)
                  for edge in edges],
            'n': [name]}


def load_ordered(path):
    """Parse JSON keeping key order: each object becomes (key, value)
    pairs."""
    with open(path) as f:
        return json.load(f, object_pairs_hook=list)


def reference_input(name):
    """The merge input of a reference, as text, with absolute jplace
    paths."""
    if name == 'tempmerge':
        path = get_data_path('tmp/tempmerge')
        with open(path) as f:
            return f.read().replace(
                'data/tmp/', os.path.dirname(path) + '/')
    if name == 'empty':
        with open(get_data_path('jplace_merge/empty.input.txt')) as f:
            return f.read()
    folder = get_data_path('jplace_merge/' + name)
    with open(os.path.join(folder, 'merge.input.txt')) as f:
        text = f.read()
    return re.sub(r'^(jplace\.\d+\.json)$',
                  lambda m: os.path.join(folder, m.group(1)), text,
                  flags=re.M)


def parse_merge_input(text):
    """Split the jar's stdin format into the main tree and (subset tree,
    jplace path) pairs."""
    lines = text.split('\n')
    pairs = []
    i = 1
    while i + 1 < len(lines) and lines[i]:
        pairs.append((lines[i], lines[i + 1]))
        i += 2
    return lines[0], pairs


class MergeCase(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = self._tmp.name
        self.out = os.path.join(self.tmp, 'merged.json')

    def tearDown(self):
        self._tmp.cleanup()

    def write_jplace(self, name, data):
        path = os.path.join(self.tmp, name)
        with open(path, 'w') as f:
            json.dump(data, f)
        return path

    def merge(self, main_tree, subsets):
        """Merge (subset tree, jplace data) pairs; return the parsed
        output."""
        pairs = [(tree, self.write_jplace('subset%d.jplace' % i, data))
                 for i, (tree, data) in enumerate(subsets)]
        jplace_merge.merge(main_tree, pairs, self.out)
        with open(self.out) as f:
            return json.load(f)

    @staticmethod
    def labels(out):
        """Edge numbers of every output row, for alpha13 field order."""
        return [r[0] for pl in out['placements'] for r in pl['p']]


class TestReferences(MergeCase):
    """The jar's outputs, compared as parsed JSON with exact floats."""

    def check(self, name, text=None):
        main_tree, pairs = parse_merge_input(text or reference_input(name))
        jplace_merge.merge(main_tree, pairs, self.out)
        self.assertEqual(load_ordered(self.out),
                         load_ordered(get_data_path(REFERENCES[name])))

    def test_tempmerge(self):
        self.check('tempmerge')

    def test_empty(self):
        self.check('empty')

    def test_tiny_alpha13(self):
        self.check('tiny-alpha13')

    def test_tiny_alpha17(self):
        self.check('tiny-alpha17')

    def test_trees_without_semicolon(self):
        text = '\n'.join(line[:-1] if line.endswith(';') else line
                         for line in reference_input('tempmerge').split('\n'))
        self.check('tempmerge', text)

    def test_rows_on_one_line(self):
        main_tree, pairs = parse_merge_input(reference_input('tempmerge'))
        jplace_merge.merge(main_tree, pairs, self.out)
        with open(self.out) as f:
            text = f.read()
        rows = sum(len(pl['p']) for pl in json.loads(text)['placements'])
        # a row is a bracketed list of numbers; the tree's [n] labels have
        # no comma
        one_line_rows = sum(
            len(re.findall(r'\[-?\d[^\[\]\n]*,[^\[\]\n]*\]', line))
            for line in text.split('\n'))
        self.assertEqual(one_line_rows, rows)

    def test_debug_entry(self):
        result = subprocess.run(
            [sys.executable, '-m', 'sepp.jplace_merge', self.out],
            input=reference_input('tempmerge'), capture_output=True,
            text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(load_ordered(self.out),
                         load_ordered(get_data_path(REFERENCES['tempmerge'])))


class TestEdgeMapping(MergeCase):
    def test_curly_and_square_dialects(self):
        edges = sorted(JPLACE_TO_LABEL)
        square = JPLACE_TREE.replace('{', '[').replace('}', ']')
        for tree in (JPLACE_TREE, square):
            with self.subTest(tree=tree):
                out = self.merge(MAIN, [(MAIN, jplace(
                    tree, [placement_on(edges)]))])
                self.assertEqual(self.labels(out),
                                 [JPLACE_TO_LABEL[e] for e in edges])

    def test_rerooted_jplace_tree(self):
        cases = {
            # rooted where D and E join: edge 6 holds A, B and C, the
            # complement of label 6's D and E
            '(D:0.5{0},E:0.6{1},((A:0.1{2},B:0.2{3}):0.3{4},C:0.4{5})'
            ':0.7{6}){7};':
                {0: 4, 1: 5, 2: 0, 3: 1, 4: 2, 5: 3, 6: 6},
            # rooted on an edge: both root edges, 2 and 7, split AB|CDE
            '((A:0.1{0},B:0.2{1}):0.15{2},(C:0.4{3},(D:0.5{4},E:0.6{5})'
            ':0.7{6}):0.15{7}){8};':
                {0: 0, 1: 1, 2: 2, 3: 3, 4: 4, 5: 5, 6: 6, 7: 2},
        }
        for tree, expected in cases.items():
            with self.subTest(tree=tree):
                edges = sorted(expected)
                out = self.merge(MAIN, [(MAIN, jplace(
                    tree, [placement_on(edges)]))])
                self.assertEqual(self.labels(out),
                                 [expected[e] for e in edges])

    def test_two_child_root_in_subset_tree(self):
        # The subset tree's root has two children, so its edges [2] and [7]
        # split AB|CDE alike. This jplace tree is unrooted: its edge 2 is
        # above AB, the clade below [2], and no edge of it is above CDE.
        main = ('((A:0.1[0],B:0.2[1]):0.3[2],(C:0.4[3],(D:0.5[4],'
                'E:0.6[5]):0.7[6]):0.8[7]);')
        tree = ('((A:0.1{0},B:0.2{1}):0.3{2},C:0.4{3},(D:0.5{4},'
                'E:0.6{5}):0.7{6}){7};')
        out = self.merge(main, [(main, jplace(tree, [placement_on([2, 6])]))])
        self.assertEqual(self.labels(out), [2, 6])

    def test_two_child_root_kept_in_jplace_tree(self):
        # pplacer keeps a two-child subset root (-S centroid or midpoint).
        # Its root edges, {4} above CDE and {7} above AB, share a split but
        # are different edges: each maps to the subset edge above the same
        # clade, [7] and [2] (review finding 1.1).
        main = ('((A:0.1[0],B:0.2[1]):0.3[2],(C:0.4[3],(D:0.5[4],'
                'E:0.6[5]):0.7[6]):0.8[7]);')
        tree = ('((C:0.4{0},(D:0.5{1},E:0.6{2}):0.7{3}):0.8{4},'
                '(A:0.1{5},B:0.2{6}):0.3{7}){8};')
        out = self.merge(main, [(main, jplace(tree, [placement_on([4, 7])]))])
        self.assertEqual(self.labels(out), [7, 2])

    def test_quoted_leaf_names(self):
        main = "(('A B':0.1[0],C:0.2[1]):0.3[2],'D':0.4[3],E:0.5[4]);"
        tree = "((C:0.2{0},'A B':0.1{1}):0.3{2},E:0.5{3},D:0.4{4}){5};"
        out = self.merge(main, [(main, jplace(tree,
                                              [placement_on([1, 3, 4])]))])
        self.assertEqual(self.labels(out), [0, 4, 3])
        self.assertEqual(out['tree'],
                         '((A B:0.1[0],C:0.2[1]):0.3[2],D:0.4[3],E:0.5[4]);')


class TestFields(MergeCase):
    def test_field_order(self):
        for fields in (ALPHA13_FIELDS, ALPHA17_FIELDS):
            with self.subTest(fields=fields):
                rows = [row(fields, edge_num=5, likelihood=-1000.5,
                            like_weight_ratio=0.75, distal_length=0.5,
                            pendant_length=0.125),
                        row(fields, edge_num=4, likelihood=-1001.5,
                            like_weight_ratio=0.25, distal_length=0.0625,
                            pendant_length=0.25)]
                out = self.merge(MAIN, [(MAIN, jplace(
                    JPLACE_TREE, [{'p': rows, 'n': ['q1']}], fields))])
                self.assertEqual(out['fields'], fields)
                got = [dict(zip(out['fields'], r))
                       for r in out['placements'][0]['p']]
                self.assertEqual(got, [
                    dict(edge_num=2, likelihood=-1000.5,
                         like_weight_ratio=0.75, distal_length=0.99 * 0.3,
                         pendant_length=0.125),
                    dict(edge_num=0, likelihood=-1001.5,
                         like_weight_ratio=0.25, distal_length=0.0625,
                         pendant_length=0.25)])

    def test_fields_from_last_jplace(self):
        out = self.merge(MAIN, [
            (MAIN, jplace(JPLACE_TREE, [placement_on([4])], ALPHA13_FIELDS)),
            (MAIN, jplace(JPLACE_TREE,
                          [placement_on([4], ALPHA17_FIELDS, 'q2')],
                          ALPHA17_FIELDS))])
        self.assertEqual(out['fields'], ALPHA17_FIELDS)
        placements = out['placements']
        self.assertEqual([pl['n'] for pl in placements], [['q1'], ['q2']])
        # each subset's rows keep their own column order
        values = dict(edge_num=0, likelihood=-1000.5, like_weight_ratio=0.5,
                      distal_length=0.0625, pendant_length=0.125)
        self.assertEqual(placements[0]['p'], [row(ALPHA13_FIELDS, **values)])
        self.assertEqual(placements[1]['p'], [row(ALPHA17_FIELDS, **values)])


class TestDistalCap(MergeCase):
    def test_cap(self):
        # The subset tree's edge [2] is 0.9 long; the full tree's is 0.3.
        # The cap uses the full tree's length.
        subset = ('((A:0.1[0],B:0.2[1]):0.9[2],C:0.4[3],(D:0.5[4],'
                  'E:0.6[5]):0.7[6]);')
        rows = [row(ALPHA13_FIELDS, edge_num=5, likelihood=-1000.5,
                    like_weight_ratio=0.5, distal_length=distal,
                    pendant_length=0.125)
                for distal in (0.5, 0.3, 0.25)]
        out = self.merge(MAIN, [(subset, jplace(
            JPLACE_TREE, [{'p': rows, 'n': ['q1']}]))])
        self.assertEqual([r[3] for r in out['placements'][0]['p']],
                         [0.99 * 0.3, 0.3, 0.25])


class TestNumberRounding(MergeCase):
    """Like the jar, numbers in placements are rounded to float32 and
    written as the shortest decimal of that float32 (the user,
    2026-11-20)."""

    def test_rounding(self):
        placement = {
            'p': [
                [4, -24898.6624772, 0.40177064517, 0.0224682910183,
                 0.0964729270055],
                [4, -1000.5, 1.0, 0.0625, 1.3801440216069e-06],
                # beyond float32's range, the double is kept; the rounded
                # distal length equals the edge's 0.3, so it isn't capped
                [5, -1000.5, 1e-50, 0.30000001, 1e39]],
            'nm': [['q1', 0.40177064517], ['q2', 1.0]]}
        out = self.merge(MAIN, [(MAIN, jplace(JPLACE_TREE, [placement]))])
        self.assertEqual(out['placements'], [{
            'p': [
                [0, -24898.662, 0.40177065, 0.022468291, 0.09647293],
                [0, -1000.5, 1, 0.0625, 1.380144e-06],
                [2, -1000.5, 1e-50, 0.3, 1e39]],
            'nm': [['q1', 0.40177065], ['q2', 1]]}])

    def test_subnormals(self):
        """Where the shortest decimal has one digit, Float.toString also
        considers two-digit decimals and writes the closest (JDK 19 and
        later). That changes the output only for deep subnormals."""
        placement = {
            'p': [[4, -1000.5, 1e-45, 0.0625, 3e-45]],
            'nm': [['q1', 2.9e-44], ['q2', -1e-45]]}
        out = self.merge(MAIN, [(MAIN, jplace(JPLACE_TREE, [placement]))])
        self.assertEqual(out['placements'], [{
            'p': [[0, -1000.5, 1.4e-45, 0.0625, 2.8e-45]],
            'nm': [['q1', 2.9e-44], ['q2', -1.4e-45]]}])


class TestEmptyInput(MergeCase):
    def test_no_subsets(self):
        for main_tree in (MAIN, MAIN[:-1]):
            with self.subTest(main_tree=main_tree):
                jplace_merge.merge(main_tree, [], self.out)
                out = load_ordered(self.out)
                self.assertEqual(out, [
                    ('tree', MAIN), ('placements', []),
                    ('metadata', [('invocation',
                                   'SEPP-generated json file (sepp 2).')]),
                    ('version', 1)])


class TestErrors(MergeCase):
    def assert_merge_error(self, subset_tree, edges, edge,
                           tree=JPLACE_TREE):
        """A good subset, then this one: JplaceMergeError names subset 1,
        its jplace path and ``edge``."""
        pairs = [
            (MAIN, self.write_jplace('good.jplace', jplace(
                JPLACE_TREE, [placement_on([4])]))),
            (subset_tree, self.write_jplace('bad.jplace', jplace(
                tree, [placement_on(edges)])))]
        with self.assertRaises(jplace_merge.JplaceMergeError) as raised:
            jplace_merge.merge(MAIN, pairs, self.out)
        message = str(raised.exception)
        self.assertIn(pairs[1][1], message)
        rest = message.replace(pairs[1][1], '')
        self.assertRegex(rest, r'\bsubset 1\b')
        self.assertRegex(rest, r'\b%d\b' % edge)

    def test_is_value_error(self):
        self.assertTrue(issubclass(jplace_merge.JplaceMergeError,
                                   ValueError))

    def test_unmatched_edge(self):
        # edge 2 splits AC|BDE, which the subset tree doesn't have
        tree = ('((A:0.1{0},C:0.4{1}):0.3{2},B:0.2{3},(D:0.5{4},'
                'E:0.6{5}):0.7{6}){7};')
        self.assert_merge_error(MAIN, [2], 2, tree)

    def test_edge_not_in_jplace_tree(self):
        self.assert_merge_error(MAIN, [99], 99)

    def test_subset_edge_without_label(self):
        subset = ('((A:0.1[0],B:0.2[1]),C:0.4[3],(D:0.5[4],E:0.6[5])'
                  ':0.7[6]);')
        self.assert_merge_error(subset, [5], 5)

    def test_placement_on_jplace_root_edge(self):
        self.assert_merge_error(MAIN, [7], 7)

    def test_label_missing_from_main_tree(self):
        subset = ('((A:0.1[0],B:0.2[1]):0.3[42],C:0.4[3],(D:0.5[4],'
                  'E:0.6[5]):0.7[6]);')
        self.assert_merge_error(subset, [5], 42)

    def assert_bad_jplace(self, text, main_tree=MAIN, subset_tree=MAIN):
        """A good subset, then a jplace file holding ``text``:
        JplaceMergeError names subset 1 and the file (review findings 1.3
        and 1.9)."""
        bad = os.path.join(self.tmp, 'bad.jplace')
        with open(bad, 'w') as f:
            f.write(text)
        # the good row is on B's edge, whose label every main tree here has
        pairs = [
            (MAIN, self.write_jplace('good.jplace', jplace(
                JPLACE_TREE, [placement_on([3])]))),
            (subset_tree, bad)]
        with self.assertRaises(jplace_merge.JplaceMergeError) as raised:
            jplace_merge.merge(main_tree, pairs, self.out)
        message = str(raised.exception)
        self.assertIn(bad, message)
        self.assertRegex(message.replace(bad, ''), r'\bsubset 1\b')
        self.assertFalse(os.path.exists(self.out))

    def test_truncated_jplace(self):
        self.assert_bad_jplace('{"tree": "x", "placem')

    def test_non_finite_numbers(self):
        good = json.dumps(jplace(JPLACE_TREE, [placement_on([4])]))
        for token in ('-inf', 'nan'):
            with self.subTest(token=token):
                self.assert_bad_jplace(good.replace('-1000.5', token))

    def test_missing_keys(self):
        for key in ('tree', 'placements', 'fields'):
            with self.subTest(key=key):
                data = jplace(JPLACE_TREE, [placement_on([4])])
                del data[key]
                self.assert_bad_jplace(json.dumps(data))

    def test_label_not_a_number(self):
        # edge A's label is [x] in both trees, so it has a length, but it
        # isn't an edge number
        tree = MAIN.replace('[0]', '[x]')
        self.assert_bad_jplace(
            json.dumps(jplace(JPLACE_TREE, [placement_on([4])])),
            main_tree=tree, subset_tree=tree)

    def test_debug_entry_empty_input(self):
        result = subprocess.run(
            [sys.executable, '-m', 'sepp.jplace_merge',
             os.path.join(self.tmp, 'out.json')],
            input='', capture_output=True, text=True, cwd=REPO_ROOT)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('JplaceMergeError', result.stderr)
        self.assertNotIn('IndexError', result.stderr)

    def test_non_finite_constants(self):
        # review finding 2.1: Python's json reads NaN and Infinity, and a
        # number beyond a double's range becomes infinite
        good = json.dumps(jplace(JPLACE_TREE, [placement_on([4])]))
        for token in ('NaN', 'Infinity', '-Infinity', '-1e400'):
            with self.subTest(token=token):
                self.assert_bad_jplace(good.replace('-1000.5', token))

    def test_malformed_structure(self):
        # review findings 2.2, 2.3 and 2.4
        def bad(**changes):
            data = jplace(JPLACE_TREE, [placement_on([4])])
            data.update(changes)
            return json.dumps(data)
        row = [4, -1000.5, 0.5, 0.0625, 0.125]
        cases = {
            'a number': '5',
            'a string': json.dumps('tree placements fields'),
            'deep nesting': '[' * 100000,
            'edge label {x}': bad(tree=JPLACE_TREE.replace('{3}', '{x}')),
            'root label {r}': bad(tree=JPLACE_TREE.replace('{7}', '{r}')),
            'tree null': bad(tree=None),
            'fields a string': bad(fields='edge_num distal_length'),
            'placements an object': bad(placements={}),
            'placement without p': bad(placements=[{'n': ['q1']}]),
            'short row': bad(placements=[{'p': [[4]], 'n': ['q1']}]),
            'edge number a list': bad(
                placements=[{'p': [[[4]] + row[1:]], 'n': ['q1']}]),
            'distal length null': bad(
                placements=[{'p': [row[:3] + [None, 0.125]], 'n': ['q1']}]),
        }
        for case, text in cases.items():
            with self.subTest(case=case):
                self.assert_bad_jplace(text)

    def test_label_not_plain_digits(self):
        # review finding 2.12: int() reads 1_0 as 10 and +3 as 3
        for label in ('1_0', '+3'):
            with self.subTest(label=label):
                tree = MAIN.replace('[0]', '[%s]' % label)
                self.assert_bad_jplace(
                    json.dumps(jplace(JPLACE_TREE, [placement_on([4])])),
                    main_tree=tree, subset_tree=tree)

    def test_jplace_leaves_differ(self):
        # review finding 2.6: a jplace tree without E, then one with an
        # extra leaf F
        trees = ('((A:0.1{0},B:0.2{1}):0.3{2},C:0.4{3},D:0.5{4}){5};',
                 '((E:0.6{0},D:0.5{1}):0.7{2},(B:0.2{3},A:0.1{4}):0.3{5},'
                 '(C:0.4{6},F:0.1{7}):0.1{8}){9};')
        for tree in trees:
            with self.subTest(tree=tree):
                self.assert_bad_jplace(
                    json.dumps(jplace(tree, [placement_on([0])])))

    def test_main_tree_length_not_a_number(self):
        # review finding 2.8
        for length in ('x', ''):
            with self.subTest(length=length):
                main = MAIN.replace('0.1[0]', '%s[0]' % length)
                with self.assertRaises(
                        jplace_merge.JplaceMergeError) as raised:
                    self.merge(main, [(MAIN, jplace(
                        JPLACE_TREE, [placement_on([3])]))])
                self.assertIn('main tree', str(raised.exception))
                self.assertFalse(os.path.exists(self.out))

    def test_output_is_an_input(self):
        # review finding 2.9: the input must survive
        path = self.write_jplace('p.jplace', jplace(
            JPLACE_TREE, [placement_on([4])]))
        with open(path) as f:
            before = f.read()
        with self.assertRaises(jplace_merge.JplaceMergeError):
            jplace_merge.merge(MAIN, [(MAIN, path)], path)
        with open(path) as f:
            self.assertEqual(f.read(), before)

    def test_debug_entry_blank_main_tree(self):
        # review finding 2.10
        for text in ('\n', '  \n'):
            with self.subTest(text=text):
                result = subprocess.run(
                    [sys.executable, '-m', 'sepp.jplace_merge',
                     os.path.join(self.tmp, 'out.json')],
                    input=text, capture_output=True, text=True,
                    cwd=REPO_ROOT)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn('JplaceMergeError', result.stderr)


class TestEncoding(MergeCase):
    def test_jplace_read_as_utf8(self):
        """Review finding 2.7: a non-ASCII query name survives a
        non-UTF-8 locale."""
        env = dict(os.environ, PYTHONUTF8='0', LC_ALL='en_US.ISO8859-1',
                   LANG='en_US.ISO8859-1')
        probe = subprocess.run(
            [sys.executable, '-c',
             'import locale; print(locale.getpreferredencoding(False))'],
            env=env, capture_output=True, text=True)
        encoding = re.sub(r'[-_]', '', probe.stdout.strip()).upper()
        if encoding not in ('ISO88591', 'LATIN1'):
            self.skipTest('the locale en_US.ISO8859-1 is not available')
        name = 'café'
        path = os.path.join(self.tmp, 'u.jplace')
        with open(path, 'w', encoding='utf-8') as f:
            json.dump(jplace(JPLACE_TREE, [placement_on([4], name=name)]), f,
                      ensure_ascii=False)
        result = subprocess.run(
            [sys.executable, '-m', 'sepp.jplace_merge', self.out],
            input='%s\n%s\n%s\n\n' % (MAIN, MAIN, path), env=env,
            capture_output=True, text=True, cwd=REPO_ROOT)
        self.assertEqual(result.returncode, 0, result.stderr)
        with open(self.out, encoding='utf-8') as f:
            self.assertEqual(json.load(f)['placements'][0]['n'], [name])

    def test_unused_bad_edges_are_fine(self):
        # the subset tree's AB edge has no label, but no row is on it
        subset = ('((A:0.1[0],B:0.2[1]),C:0.4[3],(D:0.5[4],E:0.6[5])'
                  ':0.7[6]);')
        out = self.merge(MAIN, [(subset, jplace(JPLACE_TREE,
                                                [placement_on([4])]))])
        self.assertEqual(self.labels(out), [0])


class TestJavaRemoved(unittest.TestCase):
    def test_no_merge_json_job(self):
        import sepp.jobs
        self.assertFalse(hasattr(sepp.jobs, 'MergeJsonJob'))

    def test_no_jsonmerger_config_sections(self):
        for config in ('default.main.config',
                       'sepp-package/sepp/default.main.config',
                       'test/unittest/data/configs/test3.config'):
            with self.subTest(config=config):
                with open(os.path.join(REPO_ROOT, config)) as f:
                    self.assertNotIn('[jsonmerger]', f.read())


if __name__ == '__main__':
    unittest.main()
