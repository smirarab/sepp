"""
Merge pplacer's jplace files into SEPP's placement output.

SEPP places fragments on each placement subset's tree with pplacer, which
writes one jplace file per subset. ``merge`` maps each placement's edge onto
the full tree's edge numbers and writes a single file. It replaces
tools/merge/seppJsonMerger.jar, and its output equals that jar's, with two
exceptions. At a subset root with two children (``-S centroid`` or
``-S midpoint``), the jar chose between the root's two edges by hash order,
where this maps each to its own edge. Malformed input, which the jar crashed
on or wrote through, raises JplaceMergeError.

For debugging, ``python -m sepp.jplace_merge <out>`` reads the jar's input
format on stdin: the full tree on the first line, then a subset tree and its
jplace path on each following pair of lines, then an empty line.
"""
import json
import math
import os
import re
import struct
import sys
from decimal import Decimal
from fractions import Fraction

INVOCATION = 'SEPP-generated json file (sepp 2).'

# ":<length>[<label>]", SEPP's way of writing an edge with a length
_LENGTH_LABEL = re.compile(r':([^\[\](),:;]*)\[([^\]]*)\]')
# a quoted name, a delimiter, or other text
_TOKENS = re.compile(r"'(?:[^']|'')*'|[(),:;\[\]{}]|[^(),:;\[\]{}']+")
# a jplace edge whose split isn't in the subset tree
_UNMATCHED = object()


class JplaceMergeError(ValueError):
    """The input can't be merged: it is malformed, or a placement can't be
    mapped onto the full tree. The message names the subset and jplace
    path, the main tree, or the input."""


def merge(main_tree, subsets, out_path):
    """Merge pplacer's placements for every subset into ``out_path``.

    main_tree: the full tree in SEPP's labelled Newick, where each edge with
        a length is written ``:<length>[<label>]``. The trailing ``;`` is
        optional.
    subsets: (subset tree, jplace path) pairs. Each subset tree is labelled
        with the full tree's edge numbers.

    Each row's edge number becomes the label of the subset tree edge above
    the same clade, or failing that, with the same split (``_edge_labels``).
    A distal length longer than that edge's length in the full tree becomes
    0.99 times that length. Numbers in placements are rounded as the jar
    rounded them (``_jar_number``). Malformed input raises
    JplaceMergeError, and leaves no output file.
    """
    tree = main_tree.replace("'", '')
    if not tree.strip(' \t;'):
        raise JplaceMergeError('the main tree is empty')
    if not tree.endswith(';'):
        tree += ';'
    lengths = _lengths(tree)
    for index, (_, path) in enumerate(subsets):
        if (os.path.exists(out_path) and os.path.exists(path)
                and os.path.samefile(path, out_path)):
            raise JplaceMergeError('subset %d (%s): the output path is this '
                                   'jplace file' % (index, path))
    with open(out_path, 'w') as out:
        try:
            _write_merged(out, tree, lengths, subsets)
        except BaseException:
            out.close()
            os.remove(out_path)
            raise


def _lengths(tree):
    """The full tree's edge lengths, by label."""
    lengths = {}
    for length, label in _LENGTH_LABEL.findall(tree):
        try:
            lengths[label] = float(length)
        except ValueError:
            raise JplaceMergeError(
                'main tree: edge [%s] has length %r, which is not a number'
                % (label, length)) from None
    return lengths


def _write_merged(out, tree, lengths, subsets):
    """Write the merged file, reading one jplace at a time."""
    out.write('{\n  "tree": %s,\n  "placements": [' % json.dumps(tree))
    fields = None
    first = True
    for index, (subset_tree, path) in enumerate(subsets):
        with open(path, encoding='utf-8') as f:
            try:
                jplace = json.load(f, parse_float=_jar_number,
                                   parse_constant=_reject_constant)
            except (ValueError, RecursionError) as e:
                raise JplaceMergeError('subset %d (%s): not valid JSON: %s'
                                       % (index, path, e)) from None
        _relabel(index, path, subset_tree, jplace, lengths)
        for placement in jplace['placements']:
            _write_placement(out, placement, first)
            first = False
        fields = jplace['fields']
    out.write('\n  ],\n  "metadata": {\n    "invocation": %s\n  },\n'
              '  "version": 1' % json.dumps(INVOCATION))
    if fields is not None:
        out.write(',\n  "fields": %s' % json.dumps(fields))
    out.write('\n}\n')


def _relabel(index, path, subset_tree, jplace, lengths):
    """Rewrite each row's edge number and cap its distal length."""
    def error(message):
        return JplaceMergeError('subset %d (%s): %s' % (index, path, message))

    if not isinstance(jplace, dict):
        raise error('the jplace is not a JSON object')
    missing = [key for key in ('tree', 'placements', 'fields')
               if key not in jplace]
    if missing:
        raise error('the jplace has no %s' % ', '.join(missing))
    tree, placements, fields = (jplace['tree'], jplace['placements'],
                                jplace['fields'])
    if not isinstance(tree, str):
        raise error('its tree is not a string')
    if not isinstance(placements, list):
        raise error('its placements are not a list')
    if not isinstance(fields, list):
        raise error('its fields are not a list')
    if 'edge_num' not in fields or 'distal_length' not in fields:
        raise error('fields %s lack edge_num or distal_length' % fields)
    edge_col = fields.index('edge_num')
    distal_col = fields.index('distal_length')
    try:
        labels, root_edge = _edge_labels(subset_tree, tree)
    except ValueError as e:
        raise error(str(e)) from None
    for placement in placements:
        rows = placement.get('p') if isinstance(placement, dict) else None
        if not isinstance(rows, list):
            raise error('a placement has no list of rows, "p"')
        for row in rows:
            if (not isinstance(row, list)
                    or len(row) <= max(edge_col, distal_col)):
                raise error('a row is not a list of the fields %s: %s'
                            % (fields, json.dumps(row)))
            edge = row[edge_col]
            if not _is_number(edge):
                raise error('a row has edge number %s' % json.dumps(edge))
            if not _is_number(row[distal_col]):
                raise error('a row has distal length %s'
                            % json.dumps(row[distal_col]))
            if edge not in labels:
                if edge == root_edge:
                    raise error("a placement is on jplace edge %s, the "
                                "jplace tree's root edge" % edge)
                raise error('jplace edge %s is not in the jplace tree' % edge)
            label = labels[edge]
            if label is _UNMATCHED:
                raise error('jplace edge %s matches no edge of the subset '
                            'tree' % edge)
            if label is None:
                raise error('jplace edge %s matches a subset tree edge '
                            'without a label' % edge)
            if label not in lengths:
                raise error('jplace edge %s maps to label %s, which has no '
                            'length in the full tree' % (edge, label))
            if not _is_edge_number(label):
                raise error('jplace edge %s maps to label %s, which is not '
                            'an edge number' % (edge, label))
            row[edge_col] = int(label)
            length = lengths[label]
            if row[distal_col] > length:
                row[distal_col] = 0.99 * length


def _is_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _is_edge_number(text):
    """True for plain ASCII digits; int() also takes '+3', ' 7' and '1_0'."""
    return text.isascii() and text.isdigit()


def _edge_number(text):
    """A jplace tree's edge label as an int."""
    if not _is_edge_number(text):
        raise ValueError("the jplace tree's edge label {%s} is not an edge "
                         "number" % text)
    return int(text)


def _reject_constant(name):
    """json.load's hook for NaN, Infinity and -Infinity."""
    raise ValueError('%s is not a finite number' % name)


def _edge_labels(subset_tree, jplace_tree):
    """Map each jplace edge number to the label of the subset tree edge
    above the same clade, or failing that, with the same split.

    pplacer keeps the subset tree's rooting, so the clade below an edge
    identifies it, even at a root with two children, whose two edges share
    one split. A jplace tree rooted elsewhere has clades the subset tree
    lacks; then a leaf set and its complement are the same split, and when
    two subset edges share it, the first in postorder wins. A row matched
    through its complement keeps its distal length as pplacer gave it,
    measured from the other end of the edge, as the jar did; since pplacer
    keeps the rooting, real runs don't need this fallback. Returns the map
    and the jplace root's number. A value is the label's text, None for an
    edge without a label, or _UNMATCHED. Raises ValueError for a jplace
    tree whose leaves differ from the subset tree's, or whose edge labels
    aren't edge numbers.
    """
    bits = {}
    subset_edges, _, full = _edges(subset_tree, bits)
    by_clade = {}
    by_split = {}
    for label, mask in subset_edges:
        by_clade.setdefault(mask, label)
        by_split.setdefault(min(mask, full ^ mask), label)
    jplace_edges, root_label, jplace_full = _edges(jplace_tree, bits)
    if jplace_full != full:
        raise ValueError("the jplace tree's leaves differ from the subset "
                         "tree's")
    labels = {}
    for number, mask in jplace_edges:
        if number is None:
            continue
        if mask in by_clade:
            labels[_edge_number(number)] = by_clade[mask]
        else:
            labels[_edge_number(number)] = by_split.get(
                min(mask, full ^ mask), _UNMATCHED)
    root_edge = None if root_label is None else _edge_number(root_label)
    return labels, root_edge


def _edges(newick, bits):
    """(label, leaf mask) for each edge of a tree, in postorder; the root's
    label; and the root's mask. ``bits`` maps leaf names to masks, and gains
    a new bit for each new name."""
    root = _parse(newick)
    edges = []
    stack = [(root, False)]
    while stack:
        node, visited = stack.pop()
        if node.children and not visited:
            stack.append((node, True))
            stack.extend((child, False) for child in reversed(node.children))
            continue
        if node.children:
            for child in node.children:
                node.mask |= child.mask
        else:
            node.mask = bits.setdefault(node.name, 1 << len(bits))
        if node is not root:
            edges.append((node.label, node.mask))
    return edges, root.label, root.mask


class _Node:
    __slots__ = ('children', 'name', 'label', 'mask')

    def __init__(self):
        self.children = []
        self.name = None
        self.label = None
        self.mask = 0


def _parse(newick):
    """Parse Newick, keeping names without their surrounding quotes and edge
    labels written ``[n]`` or ``{n}``. Lengths are ignored."""
    root = node = _Node()
    parents = []
    field = 'name'
    for match in _TOKENS.finditer(newick):
        token = match.group()
        if token == '(':
            parents.append(node)
            node = _Node()
            parents[-1].children.append(node)
            field = 'name'
        elif token == ',':
            node = _Node()
            parents[-1].children.append(node)
            field = 'name'
        elif token == ')':
            node = parents.pop()
            field = 'name'
        elif token == ':':
            field = 'length'
        elif token in ('[', '{'):
            field = 'label'
        elif token in (']', '}'):
            field = None
        elif token == ';':
            break
        else:
            text = token.strip()
            if text and field == 'name':
                node.name = text[1:-1] if text.startswith("'") else text
            elif text and field == 'label':
                node.label = text
    return root


def _jar_number(text):
    """A decimal number from a jplace, as the jar wrote it.

    The jar's JSON library (json-lib, with commons-lang's createNumber) read
    each decimal as a Java float, then wrote it from Float.toString. So the
    value is rounded to float32, and written as the shortest decimal that
    identifies that float32. Where float32 overflows, or underflows to zero
    for a non-zero number, the double is kept.
    """
    if math.isinf(float(text)):
        raise ValueError('%s is beyond the range of a double' % text)
    single = _parse_float32(text)
    if single is None or (single == 0 and float(text) != 0):
        return float(text)
    return _shortest_float32(single)


def _parse_float32(text):
    """Decimal text rounded once to float32, ties to even, as Java's
    Float.parseFloat does. None when it overflows."""
    double = float(text)
    single = _float32(double)
    if single is None or single == double:
        return single
    other = _next_float32(single, double)
    # Rounding to a double first can land exactly halfway between two
    # float32s; then the exact decimal decides.
    if single + other == 2 * double:
        exact = Fraction(text)
        if exact != Fraction(double):
            return other if (exact > double) == (other > single) else single
    return single


def _float32(value):
    """The float32 nearest to a double, or None when it overflows."""
    try:
        return struct.unpack('<f', struct.pack('<f', value))[0]
    except OverflowError:
        return None


def _float32_bits(value):
    return struct.unpack('<I', struct.pack('<f', value))[0]


def _next_float32(value, toward):
    """The float32 next to ``value`` in the direction of ``toward``."""
    if value == 0:
        smallest = struct.unpack('<f', struct.pack('<I', 1))[0]
        return smallest if toward > 0 else -smallest
    step = 1 if (toward > value) == (value > 0) else -1
    return struct.unpack('<f', struct.pack('<I',
                                           _float32_bits(value) + step))[0]


def _shortest_float32(single):
    """The shortest decimal that rounds to this float32, as a double. Among
    decimals of that length, the closest one, as Java's Float.toString
    chooses (JDK 19 and later). When one digit suffices, Java chooses the
    closest of one or two digits instead, which matters only for deep
    subnormals: 1.4e-45, not 1e-45.

    If some decimal of n digits rounds to ``single``, so does one of n + 1
    digits, so the shortest length can be found by bisection. Nine digits
    always suffice.
    """
    shortest = None
    low, high = 1, 9
    while low <= high:
        digits = (low + high) // 2
        text = _closest_decimal(single, digits)
        if text is None:
            low = digits + 1
        else:
            shortest, high = text, digits - 1
    if low == 1:
        # Every one-digit decimal is also a two-digit one (d.0), so the
        # closest two-digit decimal is the closest of both lengths.
        shortest = _closest_decimal(single, 2)
    return float(shortest)


def _closest_decimal(single, digits):
    """The decimal of ``digits`` significant digits closest to ``single``
    that rounds to it, or None."""
    nearest = '%.*e' % (digits - 1, single)
    if _parse_float32(nearest) == single:
        return nearest
    # The values that round to ``single`` lie within half a float32 gap of
    # it. Only at a power of two is the gap below narrower than the gap
    # above, so that the decimal on the far side can round to it when the
    # nearest doesn't.
    if _float32_bits(single) & 0x7fffff:
        return None
    nearest = Decimal(nearest)
    step = Decimal(1).scaleb(nearest.adjusted() - digits + 1)
    other = nearest + step if Decimal(single) > nearest else nearest - step
    other = str(other)
    return other if _parse_float32(other) == single else None


def _write_placement(out, placement, first):
    """Write one placement object, each row on its own line."""
    out.write('\n    {' if first else ',\n    {')
    for i, (key, value) in enumerate(placement.items()):
        out.write(',' if i else '')
        if key == 'p':
            rows = ','.join('\n        ' + json.dumps(row) for row in value)
            out.write('\n      "p": [%s\n      ]' % rows)
        else:
            out.write('\n      %s: %s' % (json.dumps(key), json.dumps(value)))
    out.write('\n    }')


def _read_input(stream):
    """The jar's input format: the main tree, and (subset tree, jplace path)
    pairs up to an empty line or the end."""
    lines = [line.rstrip('\r\n') for line in stream]
    if not lines:
        raise JplaceMergeError('the input is empty: there is no main tree')
    subsets = []
    i = 1
    while i < len(lines) and lines[i]:
        if i + 1 >= len(lines):
            raise JplaceMergeError('subset tree on line %d has no jplace '
                                   'path' % (i + 1))
        subsets.append((lines[i], lines[i + 1]))
        i += 2
    return lines[0], subsets


def main(argv=None):
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 1:
        sys.stderr.write('usage: python -m sepp.jplace_merge <out> < input\n')
        return 2
    main_tree, subsets = _read_input(sys.stdin)
    merge(main_tree, subsets, args[0])
    return 0


if __name__ == '__main__':
    sys.exit(main())
