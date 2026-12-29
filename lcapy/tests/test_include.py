import pytest
from sympy import Rational

from lcapy import Circuit


FILENAMES = (
    ('subnet', 'sub.sch'),
    ('dir with spaces', 'sub.sch'),
    ('dir with spaces', 'sub file.sch'),
    ('subnet', 'sub as file.sch'),
)


def write_subnet(tmp_path, directory, filename):
    path = tmp_path / directory / filename
    path.parent.mkdir(exist_ok=True)
    path.write_text('R1 1 2 5\n')
    return path


@pytest.mark.parametrize('directory, filename', FILENAMES)
def test_include_without_namespace(tmp_path, directory, filename):
    path = write_subnet(tmp_path, directory, filename)

    cct = Circuit('.include %s\nW 2 0\nV1 1 0 3\n' % path)

    assert 'R1' in cct.elements
    assert cct.R1.I.dc.expr == Rational(3, 5)


@pytest.mark.parametrize('directory, filename', FILENAMES)
def test_include_with_namespace(tmp_path, directory, filename):
    path = write_subnet(tmp_path, directory, filename)

    cct = Circuit('.include %s as s1\nW s1.2 0\nV1 s1.1 0 3\n' % path)

    assert list(cct.subnetlists) == ['s1']
    assert 's1.R1' in cct.elements
    assert 'R1' not in cct.elements
    assert cct.s1.R1.I.dc.expr == Rational(3, 5)


def test_include_twice_with_distinct_namespaces(tmp_path):
    path = write_subnet(tmp_path, 'dir with spaces', 'sub.sch')

    cct = Circuit('.include %s as s1\n.include %s as s2\n'
                  'W s1.2 s2.1\nW s2.2 0\nV1 s1.1 0 3\n' % (path, path))

    assert 's1.R1' in cct.elements
    assert 's2.R1' in cct.elements
    assert cct.s1.R1.I.dc.expr == Rational(3, 10)
    assert cct.s2.R1.I.dc.expr == Rational(3, 10)


@pytest.mark.parametrize('directory', ('subnet', 'dir with spaces'))
def test_include_relative_to_including_file(tmp_path, directory):
    write_subnet(tmp_path, directory, 'sub.sch')
    main = tmp_path / directory / 'main.sch'
    main.write_text('.include sub.sch\nW 2 0\nV1 1 0 3\n')

    cct = Circuit(str(main))

    assert 'R1' in cct.elements


@pytest.mark.parametrize('line', ('.include', '.include   '))
def test_include_requires_filename(line):
    with pytest.raises(ValueError, match='Expecting include filename'):
        Circuit('%s\nR1 1 0 1\n' % line)


def test_include_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        Circuit('.include %s\nR1 1 0 1\n' % (tmp_path / 'missing.sch'))


def test_missing_named_include_preserves_namespace_and_alias(tmp_path):
    known = tmp_path / 'model with spaces.sch'
    known.write_text('R1 1 0 10\n')
    cct = Circuit()
    with pytest.raises(FileNotFoundError):
        cct.add(f'.include {tmp_path / "missing.sch"} as missing')
    cct.add(f'.include {known} as valid')
    assert list(cct.elements) == ['valid.R1']
    assert cct.namespace == ''
    assert cct.subnetlists == {'valid': str(known)}


def test_failed_named_include_override_keeps_existing_alias(tmp_path):
    known = tmp_path / 'known.sch'
    known.write_text('R1 1 0 10\n')
    cct = Circuit()
    cct.add(f'.include {known} as active')
    with pytest.warns(UserWarning, match='Overriding subnetlist'):
        with pytest.raises(FileNotFoundError):
            cct.add(f'.include {tmp_path / "missing.sch"} as active')
    assert list(cct.elements) == ['active.R1']
    assert cct.namespace == ''
    assert cct.subnetlists == {'active': str(known)}


def test_include_override_warning_as_error_does_not_leak_namespace(tmp_path):
    from warnings import catch_warnings, simplefilter

    known = tmp_path / 'known.sch'
    known.write_text('R1 1 0 10\n')
    cct = Circuit()
    cct.add(f'.include {known} as active')
    with catch_warnings():
        simplefilter('error', UserWarning)
        with pytest.raises(UserWarning, match='Overriding subnetlist'):
            cct.add(f'.include {tmp_path / "missing.sch"} as active')
    assert list(cct.elements) == ['active.R1']
    assert cct.namespace == ''
    assert cct.subnetlists == {'active': str(known)}


@pytest.mark.parametrize('extension', ('', '.sch'))
@pytest.mark.parametrize('alias', ('', 'stage'))
def test_include_relative_with_optional_extension(tmp_path, monkeypatch,
                                                  extension, alias):
    project = tmp_path / 'project with spaces'
    project.mkdir()
    write_subnet(project, 'modules', 'filter.sch')
    cwd = tmp_path / 'different cwd'
    cwd.mkdir()
    monkeypatch.chdir(cwd)

    main = project / 'main.sch'
    include = 'modules/filter' + extension
    prefix = alias + '.' if alias else ''
    suffix = ' as ' + alias if alias else ''
    main.write_text(f'.include {include}{suffix}\n'
                    f'W {prefix}2 0\nV1 {prefix}1 0 3\n')
    cct = Circuit(str(main))

    assert prefix + 'R1' in cct.elements
    assert cct.elements[prefix + 'R1'].I.dc.expr == Rational(3, 5)


def test_include_transformer_mesh_analysis(tmp_path):
    path = tmp_path / 'sub.sch'
    path.write_text('TF1 3 0 1 0 2\nR1 3 0 8\n')

    cct = Circuit('.include %s as s1\nW s1.0 0\nV1 s1.1 0 3\n' % path)
    la = cct.mesh_analysis()

    assert str(la.unknowns[2]) == 'V_s1_TF1p'
    assert la.A.LUsolve(la.b)[2] == 3
