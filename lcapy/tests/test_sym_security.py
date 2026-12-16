import os

import pytest

from lcapy import Circuit, expr, sympify
from lcapy.sym import parse, symbols_find
from sympy import Function, Integer


MARKER = 'LCAPY_SECURITY_MARKER'
PAYLOAD = (
    "__import__('os').environ.__setitem__("
    "'LCAPY_SECURITY_MARKER', 'executed')")
EXPRESSIONS = (
    'sympify("%s")' % PAYLOAD,
    'S("%s")' % PAYLOAD,
    'parse_expr("%s")' % PAYLOAD,
    'lambdify((), "%s")' % PAYLOAD,
    PAYLOAD,
    'value.__class__',
    '(lambda: 1)()',
    'value[0]',
    'sin(value, __class__=1)',
    'sin(value, **value)',
    'sympify("1")',
)
PYTHON_SYNTAX_ATTACKS = (
    "[__import__('os').environ.__setitem__('LCAPY_SECURITY_MARKER',"
    "'executed') for item in [1]]",
    "{__import__('os').environ.__setitem__('LCAPY_SECURITY_MARKER',"
    "'executed')} ",
    "{'key': __import__('os').environ.__setitem__("
    "'LCAPY_SECURITY_MARKER', 'executed')}",
    "(lambda: __import__('os').environ.__setitem__("
    "'LCAPY_SECURITY_MARKER', 'executed'))()",
    "(value := __import__('os').environ.__setitem__("
    "'LCAPY_SECURITY_MARKER', 'executed'))",
    "'executed' if __import__('os').environ.__setitem__("
    "'LCAPY_SECURITY_MARKER', 'executed') else 1",
    "f\"{__import__('os').environ.__setitem__("
    "'LCAPY_SECURITY_MARKER', 'executed')}\"",
    "ｓｙｍｐｉｆｙ('__import__')",
    "__import__\\\n('os')",
    "__import__ # ignored source comment\n('os')",
    'Matrix(["not a source literal"])',
    '0x10',
    '1e999',
)
LEGITIMATE_EXPRESSIONS = (
    '3 * u(t)',
    'exp(-a*t)',
    'Heaviside(t)',
    'delta(t)',
    'sin(omega*t)',
    'sqrt(2)',
    'Integral(v(tau), (tau, 0, t))',
    'Derivative(v(t), t)',
    'Sum(v(n), (n, 0, N))',
    'besselj(0, omega*t)',
    'v(t)',
    '\u03b1(t) + \u03b2',
)


@pytest.mark.parametrize('expression', EXPRESSIONS)
def test_netlist_rejects_unsafe_value_expressions(tmp_path, monkeypatch,
                                                  expression):
    monkeypatch.delenv(MARKER, raising=False)
    path = tmp_path / 'unsafe.sch'
    path.write_text('V1 1 0 {10}\nR1 1 2 {%s}\nR2 2 0 {5}\n' % expression)

    with pytest.raises((ValueError, SyntaxError, TypeError)):
        Circuit(str(path))

    assert os.environ.get(MARKER) is None


@pytest.mark.parametrize('expression', PYTHON_SYNTAX_ATTACKS)
def test_python_syntax_attacks_do_not_execute(expression, monkeypatch):
    monkeypatch.delenv(MARKER, raising=False)
    try:
        parse(expression, cache=False)
    except (ValueError, SyntaxError, TypeError):
        pass

    assert os.environ.get(MARKER) is None


@pytest.mark.parametrize('expression', LEGITIMATE_EXPRESSIONS)
def test_symbolic_value_expressions_remain_supported(expression):
    assert sympify(expression) is not None


def test_braced_time_domain_value_remains_supported():
    circuit = Circuit('V1 1 0 {3 * u(t)}\nR1 1 0 {10}')

    assert circuit.V1 is not None


@pytest.mark.parametrize('expression, expected', (
    (' 3*t', '3*t'),
    ('x__1', 'x__1'),
    ('R__a*s', 'R__a*s'),
    ('lambda', 'lambda'),
    ('in', 'in'),
    ('is', 'is'),
    ('diff(x(t),t)', 'Derivative(x(t), t)'),
    ('integrate(x(t),t)', 'Integral(x(t), t)'),
    ('summation(n,(n,0,3))', '6'),
    ('product(n,(n,1,3))', '6'),
    ('cbrt(t)', 't**(1/3)'),
    ('root(t,3)', 't**(1/3)'),
    ('real_root(x,3)', 'x**(1/3)'),
    ('Matrix([[1,2],[3,4]])', 'Matrix([\n[1, 2],\n[3, 4]])'),
))
def test_master_parser_regressions(expression, expected):
    assert repr(expr(expression).sympy) == expected


def test_limit_and_attribute_access_match_parser_contract():
    with pytest.raises(ValueError, match='Constant expression Limit'):
        expr('limit(x(t),t,0)')

    with pytest.raises(ValueError, match='Attribute access'):
        parse('x(t).diff(t)', cache=False)

    assert symbols_find('unknown') == ['unknown']
    with pytest.raises(ValueError, match='Attribute access'):
        symbols_find('x.__class__')
    with pytest.raises(ValueError, match='Unsupported token'):
        symbols_find("'source string'")


def test_removed_callables_are_symbols_unless_called():
    for name in ('sympify', 'lambdify', 'test', 'solve', 'S'):
        assert str(parse(name, cache=False)) == name
        with pytest.raises(ValueError, match=name):
            parse('%s(1)' % name, cache=False)


def test_caller_namespaces_are_not_mutated_and_callables_are_rejected(
        monkeypatch):
    monkeypatch.delenv(MARKER, raising=False)
    namespace = {'x': Integer(2), '__builtins__': {'danger': True}}
    original_namespace = namespace.copy()
    assert parse('x', global_dict=namespace, cache=False) == Integer(2)
    assert namespace == original_namespace

    def unsafe_callable():
        os.environ[MARKER] = 'executed'

    assert str(parse('unsafe_callable', cache=False,
                     local_dict={'unsafe_callable': unsafe_callable})) == \
        'unsafe_callable'
    with pytest.raises(ValueError, match='unsafe_callable'):
        parse('unsafe_callable()', cache=False,
              local_dict={'unsafe_callable': unsafe_callable})
    assert os.environ.get(MARKER) is None

    class StringEvaluator:
        def __init__(self, value):
            os.environ[MARKER] = str(value)

    with pytest.raises(ValueError, match='StringEvaluator'):
        parse('StringEvaluator(1)', cache=False,
              global_dict={'StringEvaluator': StringEvaluator})
    assert os.environ.get(MARKER) is None

    class UnsafeFunction(Function):
        @classmethod
        def eval(cls, value):
            os.environ[MARKER] = str(value)

    with pytest.raises(ValueError, match='unsafe_function'):
        parse('unsafe_function(1)', cache=False,
              local_dict={'unsafe_function': UnsafeFunction})
    assert os.environ.get(MARKER) is None


def test_quoted_netlist_source_is_not_evaluated(monkeypatch):
    monkeypatch.delenv(MARKER, raising=False)
    netlist = (
        'V1 1 0 {10}\n'
        'R1 1 2 "sympify(\'__import__(\"os\').environ.__setitem__('
        '\'LCAPY_SECURITY_MARKER\',\'executed\')\')"\n'
        'R2 2 0 {5}\n')

    with pytest.raises((ValueError, SyntaxError, TypeError)):
        Circuit(netlist)

    assert os.environ.get(MARKER) is None
