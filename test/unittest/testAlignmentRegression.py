"""Check alignment and helper behavior against SEPP before the rewrite.

The outputs were recorded from master at e1e5dc6.
"""

import builtins
import errno
import gzip
import hashlib
import io
import json
import logging
import os
from pathlib import Path
import re
import subprocess
import sys

import pytest


DATA_DIR = Path(__file__).resolve().parent / "data"
REGRESSION_DIR = DATA_DIR / "regression"
REPO_ROOT = DATA_DIR.parents[2]


def load_reference(name):
    with gzip.open(REGRESSION_DIR / "alignment" / f"{name}.json.gz",
                   "rt", encoding="utf-8") as stream:
        return json.load(stream)


FASTA_CASES = load_reference("fasta_cases")
REPO_FASTAS = load_reference("fasta_repo_files")
ALIGNMENT = load_reference("alignment")
HELPERS = load_reference("helpers")


def digest(value):
    encoded = json.dumps(value, ensure_ascii=True, separators=(",", ":"))
    return hashlib.sha256(encoded.encode("ascii")).hexdigest()


def fasta_path(case, tmp_path):
    if case == "missing_path":
        return tmp_path / "missing.fasta"
    if "content" not in FASTA_CASES[case]["input"] or case.startswith("file_"):
        case = "multi_line"
    path = tmp_path / f"{case}.fasta"
    path.write_bytes(FASTA_CASES[case]["input"]["content"].encode("utf-8"))
    return path


@pytest.mark.parametrize("case", [
    name for name, record in FASTA_CASES.items() if "read_fasta" in record
])
def test_read_fasta(case, tmp_path, capsys):
    from sepp.alignment import _read_fasta

    record = FASTA_CASES[case]
    expected = record["read_fasta"]
    if case == "file_object_open_text":
        with fasta_path(case, tmp_path).open(encoding="utf-8") as stream:
            assert list(_read_fasta(stream)) == [
                tuple(pair) for pair in expected["result"]
            ]
            assert stream.closed is expected["closed_after"]
    elif case == "missing_path":
        with pytest.raises(Exception):
            list(_read_fasta(str(fasta_path(case, tmp_path))))
    elif "exception" in expected:
        source = record["input"].get("value")
        if case == "pathlib_path_source":
            source = fasta_path(case, tmp_path)
        with pytest.raises(TypeError) as error:
            list(_read_fasta(source))
        assert str(source) in str(error.value)
    else:
        source = str(fasta_path(case, tmp_path))
        if case == "file_object_stringio":
            source = io.StringIO(record["input"]["content"])
        assert list(_read_fasta(source)) == [
            tuple(pair) for pair in expected["result"]
        ]
    assert capsys.readouterr().out == expected["stdout"].replace(
        "<tmp>", str(tmp_path)
    )


def test_read_fasta_closes_opened_file(tmp_path, monkeypatch):
    import sepp.alignment as alignment

    path = str(fasta_path("multi_line", tmp_path))
    with builtins.open(path, encoding="utf-8") as stream:
        monkeypatch.setattr(alignment, "open", lambda *args, **kwargs: stream,
                            raising=False)
        assert list(alignment._read_fasta(path)) == [
            tuple(pair)
            for pair in FASTA_CASES["multi_line"]["read_fasta"]["result"]
        ]
        assert stream.closed


@pytest.mark.parametrize("case", [
    name for name, record in FASTA_CASES.items() if "read_filepath" in record
])
def test_read_filepath(case, tmp_path):
    from sepp.alignment import MutableAlignment

    record = FASTA_CASES[case]
    expected = record["read_filepath"]
    path = str(fasta_path(case, tmp_path))
    alignment = MutableAlignment()
    kwargs = {}
    if "file_format" in record["input"]:
        kwargs["file_format"] = record["input"]["file_format"]
    if "exception" not in expected:
        result = alignment.read_filepath(path, **kwargs)
        assert (result is alignment) is expected["returns_self"]
        assert [list(pair) for pair in alignment.items()] == expected["result"]
    elif case == "missing_path":
        with pytest.raises(FileNotFoundError):
            alignment.read_filepath(path, **kwargs)
    else:
        with pytest.raises(NotImplementedError) as error:
            alignment.read_filepath(path, **kwargs)
        assert kwargs["file_format"] in str(error.value)


@pytest.fixture(scope="module")
def repository_fasta_paths():
    fasta_paths = set()
    for path in DATA_DIR.rglob("*"):
        if not path.is_file() or REGRESSION_DIR in path.parents:
            continue
        with path.open("rb") as stream:
            first_line = next((line.lstrip() for line in stream
                               if line.strip()), b"")
        if first_line.startswith(b">"):
            fasta_paths.add(path.relative_to(REPO_ROOT).as_posix())
    assert fasta_paths == REPO_FASTAS.keys()
    return fasta_paths


@pytest.mark.parametrize("relative_path", REPO_FASTAS)
def test_read_repository_fasta(relative_path, repository_fasta_paths):
    from sepp.alignment import MutableAlignment

    expected = REPO_FASTAS[relative_path]
    assert relative_path in repository_fasta_paths
    path = REPO_ROOT / relative_path
    assert hashlib.sha256(path.read_bytes()).hexdigest() == (
        expected["file_sha256"]
    )
    subject = MutableAlignment()
    assert subject.read_filepath(str(path)) is subject
    names = list(subject)
    summaries = [[name, len(sequence)] for name, sequence in subject.items()]
    assert len(subject) == expected["n_sequences"]
    assert sum(length for _, length in summaries) == expected["total_length"]
    assert digest(names) == expected["names_sha256"]
    assert digest(list(subject.items())) == expected["content_sha256"]
    assert summaries[:len(expected["first"])] == expected["first"]
    assert summaries[-len(expected["last"]):] == expected["last"]


@pytest.mark.parametrize("case", ALIGNMENT["read_only_alignment"])
def test_read_only_alignment(case):
    from sepp.alignment import MutableAlignment

    record = ALIGNMENT["read_only_alignment"][case]
    options = record["input"]
    subject = MutableAlignment()
    subject.update(options["items"])
    if options["sub_keys"] is not None:
        subject = subject.get_soft_sub_alignment(options["sub_keys"])
    assert type(subject).__name__ == options["class"]
    assert subject.get_num_taxa() == record["get_num_taxa"]["value"]
    assert subject.is_empty() is record["is_empty"]["value"]
    expected = record["is_aligned"]
    if "exception" in expected:
        with pytest.raises(ValueError) as error:
            subject.is_aligned()
        assert str(error.value) == expected["exception"]["message"]
    else:
        assert subject.is_aligned() is expected["value"]


def test_mutable_alignment_init():
    from sepp.alignment import MutableAlignment

    expected = ALIGNMENT["mutable_alignment"]["init"]
    subject = MutableAlignment()
    assert isinstance(subject, dict) is expected["is_dict"]
    assert len(subject) == expected["len"]
    assert hasattr(subject, "datatype") is expected["has_datatype_attribute"]
    assert subject.datatype is expected["datatype"]


@pytest.mark.parametrize(
    "case", ALIGNMENT["mutable_alignment"]["get_hard_sub_alignment"],
)
def test_hard_sub_alignment(case):
    from sepp.alignment import MutableAlignment

    record = ALIGNMENT["mutable_alignment"]["get_hard_sub_alignment"][case]
    options = record["input"]
    subject = MutableAlignment()
    subject.update(options["items"])
    if options["datatype"] is not None:
        subject.datatype = options["datatype"]
    sub_keys = options["sub_keys"]
    if options["sub_keys_type"] == "tuple":
        sub_keys = tuple(sub_keys)
    if "result" in record:
        expected = record["result"]
        result = subject.get_hard_sub_alignment(sub_keys)
        assert type(result).__name__ == expected["class"]
        assert (result is not subject) is expected["is_new_object"]
        assert [list(pair) for pair in result.items()] == expected["items"]
        assert result.datatype == expected["datatype"]
    else:
        exception_type = getattr(builtins, record["exception"]["type"])
        with pytest.raises(exception_type):
            subject.get_hard_sub_alignment(sub_keys)
    assert [list(pair) for pair in subject.items()] == record["base_after"]


@pytest.mark.parametrize("case", HELPERS["open_with_intermediates"])
def test_open_with_intermediates(case, tmp_path, monkeypatch):
    from sepp.filemgr import open_with_intermediates

    record = HELPERS["open_with_intermediates"][case]
    options = record["input"]
    if options["cwd"] is not None:
        monkeypatch.chdir(tmp_path)
    path = Path(options["path"].replace("<tmp>", str(tmp_path)))
    if case == "existing_directory":
        path.parent.mkdir()
    elif case == "parent_is_file":
        path.parent.touch()
    elif case == "ancestor_is_file":
        path.parent.parent.touch()
    mode = options["mode"]
    if "exception" in record:
        exception_type = getattr(builtins, record["exception"]["type"])
        with pytest.raises(exception_type) as error:
            open_with_intermediates(str(path), mode)
        if case == "parent_is_file":
            message = str(error.value)
            assert str(path) in message
            assert str(path.parent) in message.replace(str(path), "")
    else:
        expected = record["result"]
        with open_with_intermediates(str(path), mode) as stream:
            assert type(stream).__name__ == expected["class"]
            assert stream.mode == expected["mode"]
            stream.write(b"x" if "b" in mode else "x")
        assert path.read_bytes() == b"x"
    assert path.parent.is_dir() is record["parent_is_dir_after"]
    assert path.exists() is record["file_exists_after"]


def test_non_directory_parent_is_reported_when_mkdir_is_denied(
    tmp_path, monkeypatch,
):
    from sepp.filemgr import open_with_intermediates

    parent = tmp_path / "parent"
    parent.touch()
    path = parent / "out"

    def deny_mkdir(directory, **kwargs):
        raise PermissionError(errno.EPERM, "mkdir denied", directory)

    monkeypatch.setattr(os, "makedirs", deny_mkdir)
    with pytest.raises(OSError) as error:
        open_with_intermediates(path, "w")
    message = str(error.value)
    assert str(path) in message
    assert str(parent) in message.replace(str(path), "")


LOGGER_PROBE = """\
import contextlib
import io
import json
import logging
import sys

import sepp

default = sepp.get_logger()
first = sepp.get_logger("regression.probe")
sepp.get_logger("regression.probe")
logger = sepp.get_logger("regression.probe")
configured = sepp.__dict__["__set_loggers"]
result = {
    "default_name": default.name,
    "same_object": first is logger is logging.getLogger("regression.probe"),
    "handlers_after_three_calls": len(logger.handlers),
    "handler_classes": [type(handler).__name__ for handler in logger.handlers],
    "logger_level": logging.getLevelName(logger.level),
    "handler_levels": [
        logging.getLevelName(handler.level) for handler in logger.handlers
    ],
    "propagate": logger.propagate,
    "set_loggers_is_set": isinstance(configured, set),
    "set_loggers": sorted(configured),
}
info_line = sys._getframe().f_lineno + 1
logger.info("probe info message")
debug_line = sys._getframe().f_lineno + 1
logger.debug("probe debug message")

import sepp.alignment
import sepp.filemgr
import sepp.tree

alignment_logger = logging.getLogger("sepp.alignment")
result["sepp_alignment_handlers_before_reset"] = len(alignment_logger.handlers)
with contextlib.redirect_stdout(io.StringIO()):
    sepp.reset_loggers()
result["sepp_alignment_handlers_after_reset"] = len(alignment_logger.handlers)
result["alignment_LOG_is_logger"] = sepp.alignment._LOG is alignment_logger
result["set_loggers_after_reset"] = sorted(sepp.__dict__["__set_loggers"])
sepp.get_logger("sepp.alignment")
sepp.get_logger("sepp.alignment")
result["handlers_after_repeated_reset_calls"] = len(alignment_logger.handlers)
print(json.dumps({"fields": result, "line_numbers": [info_line, debug_line]}))
"""


def run_probe(tmp_path, filename, source, debug):
    path = tmp_path / filename
    path.write_text(source, encoding="utf-8")
    env = os.environ.copy()
    import_paths = [str(REPO_ROOT)]
    if env.get("PYTHONPATH"):
        import_paths.append(env["PYTHONPATH"])
    env["PYTHONPATH"] = os.pathsep.join(import_paths)
    if debug is None:
        env.pop("SEPP_DEBUG", None)
    else:
        env["SEPP_DEBUG"] = debug
    result = subprocess.run(
        [sys.executable, str(path)], cwd=tmp_path, env=env, text=True,
        capture_output=True, timeout=30,
    )
    if result.returncode:
        pytest.fail(result.stderr, pytrace=False)
    return json.loads(result.stdout), result.stderr.splitlines()


def test_logger_probe_imports_checkout_without_site(tmp_path, monkeypatch):
    run = subprocess.run

    def run_without_site(command, **kwargs):
        executable, *args = command
        return run([executable, "-S", *args], **kwargs)

    monkeypatch.delenv("PYTHONPATH", raising=False)
    monkeypatch.setattr(subprocess, "run", run_without_site)
    source = "import json\nimport sepp\nprint(json.dumps(sepp.__file__))\n"
    module_path, _ = run_probe(tmp_path, "import_probe.py", source, debug=None)
    assert Path(module_path).resolve() == REPO_ROOT / "sepp" / "__init__.py"


FORK_LOGGER_PROBE = """\
import json
import os
import signal
from threading import Event, Thread

import sepp

entered = Event()
release = Event()
get_level = sepp.get_logging_level


def pause_configuration():
    entered.set()
    if not release.wait(5):
        raise RuntimeError("parent did not release logger setup")
    return get_level()


sepp.get_logging_level = pause_configuration
worker = Thread(target=sepp.get_logger, args=("review.parent",), daemon=True)
worker.start()
try:
    if not entered.wait(5):
        raise RuntimeError("logger configuration did not start")
    pid = os.fork()
    if pid == 0:
        signal.alarm(2)
        sepp.get_logging_level = get_level
        sepp.get_logger("review.child")
        os._exit(0)
finally:
    release.set()

worker.join()
_, status = os.waitpid(pid, 0)
print(json.dumps(os.waitstatus_to_exitcode(status)))
"""


@pytest.mark.skipif(not hasattr(os, "fork"), reason="requires os.fork")
def test_get_logger_after_fork(tmp_path):
    exit_code, _ = run_probe(tmp_path, "fork_probe.py", FORK_LOGGER_PROBE,
                             debug=None)
    assert exit_code == 0


@pytest.mark.parametrize("case", [
    name for name in HELPERS["get_logger"] if name.startswith("SEPP_DEBUG=")
])
def test_get_logger(case, tmp_path):
    expected = HELPERS["get_logger"][case]
    filename = "h2_probe.py"
    result, lines = run_probe(tmp_path, filename, LOGGER_PROBE,
                              expected["SEPP_DEBUG"])
    fields = result["fields"]
    assert fields.pop("handlers_after_repeated_reset_calls") == (
        expected["sepp_alignment_handlers_after_reset"]
    )
    assert fields == {
        key: value for key, value in expected.items()
        if key not in {"SEPP_DEBUG", "log_lines"}
    }
    assert len(lines) == len(expected["log_lines"])
    for line, golden, line_number, level in zip(
        lines, expected["log_lines"], result["line_numbers"], ("INFO", "DEBUG")
    ):
        time_pattern = r"\b\d{2}:\d{2}:\d{2}\b"
        assert bool(re.search(time_pattern, line)) is (
            golden["shows_time_hh_mm_ss"]
        )
        assert (filename in line) is golden["shows_file_name"]
        without_time = re.sub(time_pattern, "", line)
        assert bool(re.search(rf"\b{line_number}\b", without_time)) is (
            golden["shows_line_number"]
        )
        assert f"{level:>8}" in line
        assert f"probe {level.lower()} message" in line


class RecordCollector(logging.Handler):
    def __init__(self):
        super().__init__()
        self.records = []

    def emit(self, record):
        self.records.append(record)


def test_log_exception_at_debug():
    from sepp import log_exception

    expected = HELPERS["log_exception"]["inside_except_debug_logger"]
    logger = logging.Logger("regression.log_exception.debug", logging.DEBUG)
    collector = RecordCollector()
    logger.addHandler(collector)
    try:
        raise ValueError("boom")
    except ValueError:
        log_exception(logger)
    assert len(collector.records) == expected["records"]
    assert [record.levelname for record in collector.records] == (
        expected["levels"]
    )
    message = logging.Formatter().format(collector.records[0])
    assert ("Traceback (most recent call last)" in message) is (
        expected["contains_traceback_header"]
    )
    assert ("ValueError: boom" in message.splitlines()) is (
        expected["contains_exception_line"]
    )


DEFAULT_LOG_LEVEL_PROBE = """\
import json
import logging

import sepp

logger = sepp.get_logger("regression.log_exception.configured")
records = []
handler = logging.Handler()
handler.emit = records.append
logger.addHandler(handler)
try:
    raise KeyError("k")
except KeyError:
    sepp.log_exception(logger)
print(json.dumps({
    "logger_level": logging.getLevelName(logger.level),
    "records": len(records),
}))
"""


def test_log_exception_is_filtered_at_default_level(tmp_path):
    expected = HELPERS["log_exception"][
        "inside_except_get_logger_default_level"
    ]
    result, _ = run_probe(tmp_path, "h3_probe.py", DEFAULT_LOG_LEVEL_PROBE,
                          debug=None)
    assert result == expected
