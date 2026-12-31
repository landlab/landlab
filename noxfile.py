import difflib
import glob
import json
import os
import pathlib
import shutil
from collections.abc import Iterable
from enum import StrEnum
from typing import TypedDict

import nox
from packaging.requirements import Requirement

PROJECT = "landlab"
ROOT = pathlib.Path(__file__).parent
PYTHON_VERSION = "3.12"
PATH = {
    "build": ROOT / "build",
    "docs": ROOT / "docs",
    "nox": pathlib.Path(".nox"),
    "requirements": ROOT / "requirements",
    "root": ROOT,
}


class TestMode(StrEnum):
    DRAFT = "draft"
    REVIEW = "review"
    RELEASE = "release"


Target = TypedDict("Target", {"os": str, "python-version": str, "cibw-only": str})


@nox.session(python=PYTHON_VERSION)
def build(session: nox.Session) -> str:
    """Build sdist and wheel dists."""
    outdir = str(PATH["build"] / "wheelhouse")

    os.environ["WITH_OPENMP"] = "1"

    session.log(f"CC = {os.environ.get('CC', 'NOT FOUND')}")
    session.install(
        "build",
        *("-r", PATH["requirements"] / "required.txt"),
    )

    session.run("python", "-m", "build", "--outdir", outdir)

    return outdir


@nox.session(python=PYTHON_VERSION)
def install(session: nox.Session) -> None:
    arg = session.posargs[0] if session.posargs else build(session)

    session.install("-r", PATH["requirements"] / "required.txt")

    if os.path.isdir(arg):
        session.install("landlab", f"--find-links={arg}", "--no-deps", "--no-index")
    elif os.path.isfile(arg):
        session.install(arg, "--no-deps")
    else:
        session.error("first argument must be either a wheel or a wheelhouse folder")


@nox.session(python=PYTHON_VERSION)
def test(session: nox.Session) -> None:
    """Run the tests."""
    session.install("-r", PATH["requirements"] / "testing.txt")
    install(session)

    session.run(
        "coverage",
        "run",
        "--source=landlab,tests",
        "--branch",
        "--module",
        "pytest",
        "--pyargs",
        "landlab",
        "./tests",
    )
    session.run("coverage", "report", "--ignore-errors", "--show-missing")
    session.run("coverage", "xml", "-o", "coverage.xml")


@nox.session(name="test-notebooks", python=PYTHON_VERSION)
def test_notebooks(session: nox.Session) -> None:
    """Run the notebooks."""
    session.install(
        "git+https://github.com/mcflugen/nbmake.git@v1.5.4-markers",
        *("-r", PATH["requirements"] / "testing.txt"),
        *("-r", PATH["requirements"] / "notebooks.txt"),
    )
    install(session)

    session.run(
        "pytest",
        "notebooks",
        "--nbmake",
        "--nbmake-kernel=python3",
        "--nbmake-timeout=3000",
        *("-n", "auto"),
        "-vvv",
    )


@nox.session(name="test-cli")
def test_cli(session: nox.Session) -> None:
    """Test the command line interface."""
    install(session)
    session.run("landlab", "--help")
    session.run("landlab", "--version")
    session.run("landlab", "index", "--help")
    session.run("landlab", "list", "--help")
    session.run("landlab", "provided-by", "--help")
    session.run("landlab", "provides", "--help")
    session.run("landlab", "used-by", "--help")
    session.run("landlab", "uses", "--help")
    session.run("landlab", "validate", "--help")


@nox.session
def lint(session: nox.Session) -> None:
    """Look for lint."""
    skip_hooks = [] if "--no-skip" in session.posargs else ["check-manifest", "pyroma"]

    if session.virtualenv.venv_backend != "none":
        session.install("pre-commit")

    session.run("pre-commit", "run", "--all-files", env={"SKIP": ",".join(skip_hooks)})


@nox.session
def towncrier(session: nox.Session) -> None:
    """Check that there is a news fragment."""
    session.install("towncrier")
    session.run("towncrier", "check", "--compare-with", "origin/master")


@nox.session(name="build-index")
def build_index(session: nox.Session) -> None:
    index_file = ROOT / "docs" / "index.toml"
    header = """
# This file was automatically generated with:
#     nox -s build-index
    """.strip()

    session.install("sphinx")
    session.install(".")

    with open(index_file, "w") as fp:
        print(header, file=fp, flush=True)
        session.run(
            "landlab", "--silent", "index", "components", "fields", "grids", stdout=fp
        )
    session.log(f"generated index at {index_file!s}")


@nox.session(name="docs-build")
def docs_build(session: nox.Session) -> None:
    """Build the docs."""
    docs_build_api(session)
    docs_build_notebook_index(session)

    session.install("-r", PATH["requirements"] / "docs.txt")

    PATH["build"].mkdir(exist_ok=True)
    session.run(
        "sphinx-build",
        *("-j", "auto"),
        *("-b", "html"),
        # "-W",
        "--keep-going",
        PATH["docs"] / "source",
        PATH["build"] / "html",
    )
    session.log(f"generated docs at {PATH['build'] / 'html'!s}")


@nox.session(name="docs-check-links")
def docs_check_links(session: nox.Session) -> None:
    """Check for working links in the docs."""
    docs_build_api(session)
    docs_build_notebook_index(session)

    session.install("-r", PATH["requirements"] / "docs.txt")

    PATH["build"].mkdir(exist_ok=True)
    session.run(
        "sphinx-build",
        *("-j", "auto"),
        *("-b", "linkcheck"),
        "--keep-going",
        PATH["docs"] / "source",
        PATH["build"] / "html",
        success_codes=(0, 1),
    )

    output_json = PATH["build"] / "html" / "output.json"

    broken_links = [
        f"{entry['filename']}:{entry['lineno']}:{entry['uri']}"
        for entry in load_linkcheck_output(output_json)
        if entry["status"] == "broken" and not entry["info"].startswith("403")
    ]

    if broken_links:
        print("\n".join(f"❌ {link}" for link in sorted(broken_links)))
        session.error(
            f"{len(broken_links)} broken links were found."
            f" see {output_json} for a complete log"
        )
    else:
        session.log("no broken links were found")


def load_linkcheck_output(filepath):
    with open(filepath) as stream:
        entries = [json.loads(line) for line in stream.readlines()]
    return entries


@nox.session(name="docs-build-api")
def docs_build_api(session: nox.Session) -> None:
    docs_dir = PATH["docs"] / "source"

    generated_dir = os.path.join(docs_dir, "generated", "api")

    if session.virtualenv.venv_backend != "none":
        session.install("-r", PATH["requirements"] / "docs.txt")

    session.log(f"generating api docs in {generated_dir}")
    session.run(
        "sphinx-apidoc",
        "-e",
        "-force",
        "--no-toc",
        "--module-first",
        *("-d", "2"),
        f"--templatedir={docs_dir / '_templates'}",
        *("-o", generated_dir),
        "src/landlab",
        "*.pyx",
        "*.so",
    )


@nox.session(name="docs-build-gallery-index", python=None)
def docs_build_notebook_index(session: nox.Session) -> None:
    docs_dir = PATH["docs"] / "source"

    for gallery in ("tutorials", "teaching"):
        gallery_index = docs_dir / "generated" / gallery / "index.md"
        os.makedirs(os.path.dirname(gallery_index), exist_ok=True)

        sections = [
            os.path.abspath(f.path)
            for f in os.scandir(docs_dir / gallery)
            if f.is_dir()
        ]

        content = (
            [f"""\
({gallery}-gallery)=

# {gallery.title()} Gallery
"""]
            + [
                format_nbgallery(section, str(docs_dir), level=2)
                for section in sorted(sections)
            ]
        )

        with open(gallery_index, "w") as fp:
            print((2 * os.linesep).join(content), file=fp)

        session.log(gallery_index)


def format_nbgallery(path, start, level=1):
    title = pathlib.Path(path).stem.replace("_", " ").title()

    p = os.path.relpath(path, start)

    files = []
    if glob.glob(os.path.join(path, "*.ipynb")):
        files += [f"/{p}/*"]
    if glob.glob(os.path.join(path, "**/*.ipynb")):
        files += [f"/{p}/**"]

    body = "\n".join(files)
    return (
        f"""\
{'#' * level} {title}

```{{nbgallery}}
:glob:

{body}
```
"""
        if files
        else ""
    )


@nox.session(name="check-versions")
def check_package_versions(session, files=("required.txt",)):
    output_lines = session.run("pip", "list", "--format=json", silent=True).splitlines()

    installed_version = {
        p["name"].lower(): p["version"] for p in json.loads(output_lines[0])
    }

    for file_ in files:
        required_version = {}
        with (PATH["requirements"] / file_).open() as fp:
            for line in fp.readlines():
                requirement = Requirement(line)
                required_version[requirement.name.lower()] = requirement.specifier

        mismatch = set()
        for name, version in required_version.items():
            if name not in installed_version or not version.contains(
                installed_version[name]
            ):
                mismatch.add(name)

        session.log(f"Checking installed package versions for {file_}")
        for name in sorted(required_version):
            print(f"[{name}]")
            print(f"requested = {str(required_version[name])!r}")
            if name in installed_version:
                print(f"installed = {installed_version[name]!r}")
            else:
                print("installed = false")

        if mismatch:
            session.warn(
                f"There were package version mismatches for packages required in {file_}"
            )


@nox.session
def locks(session: nox.Session) -> None:
    """Create lock files."""
    folders = session.posargs or [".", "docs", "notebooks"]

    session.install("pip-tools")

    def upgrade_requirements(src, dst="requirements.txt"):
        with open(dst, "wb") as fp:
            session.run("pip-compile", "--upgrade", src, stdout=fp)

    for folder in folders:
        with session.chdir(ROOT / folder):
            upgrade_requirements("requirements.in", dst="requirements.txt")

    for folder in folders:
        session.log(f"updated {ROOT / folder / 'requirements.txt'!s}")

    # session.install("conda-lock[pip_support]")
    # session.run("conda-lock", "lock", "--mamba", "--kind=lock")


@nox.session(name="sync-requirements", python=PYTHON_VERSION, venv_backend="conda")
def sync_requirements(session: nox.Session) -> None:
    """Sync requirements.in with pyproject.toml."""
    with open("requirements.in", "w") as fp:
        session.run(
            "python",
            "-c",
            """
import os, tomllib
with open("pyproject.toml", "rb") as fp:
    print(os.linesep.join(sorted(tomllib.load(fp)["project"]["dependencies"])))
""",
            stdout=fp,
        )


@nox.session(python=False, name="check-cython-files")
def check_cython_files(session: nox.Session) -> None:
    """Find cython files for extension modules."""
    cython_files = {
        str(p.relative_to(PATH["root"]))
        for p in pathlib.Path(PATH["root"] / "src" / "landlab").rglob("**/*.pyx")
    }
    print(os.linesep.join(sorted(cython_files)))

    with open("cython-files.txt") as fp:
        actual = [line.rstrip() for line in fp.readlines()]

    diff = list(
        difflib.unified_diff(
            actual, sorted(cython_files), fromfile="old", tofile="new", lineterm=""
        )
    )
    if diff:
        session.error("\n".join([""] + diff + ["cython-files.txt needs updating"]))


@nox.session
def release(session):
    """Tag, build and publish a new release to PyPI."""
    session.install("zest.releaser[recommended]")
    session.install("zestreleaser.towncrier")
    session.run("fullrelease")


@nox.session(name="publish-testpypi")
def publish_testpypi(session):
    """Publish wheelhouse/* to TestPyPI."""
    session.run("twine", "check", "build/wheelhouse/*")
    session.run(
        "twine",
        "upload",
        "--skip-existing",
        "--repository-url",
        "https://test.pypi.org/legacy/",
        "build/wheelhouse/*.tar.gz",
    )


@nox.session(name="publish-pypi")
def publish_pypi(session):
    """Publish wheelhouse/* to PyPI."""
    session.run("twine", "check", "build/wheelhouse/*")
    session.run(
        "twine",
        "upload",
        "--skip-existing",
        "build/wheelhouse/*.tar.gz",
    )


@nox.session(python=False)
def clean(session):
    """Remove all .venv's, build files and caches in the directory."""
    for folder in _args_to_folders(session.posargs):
        with session.chdir(folder):
            shutil.rmtree("build", ignore_errors=True)
            shutil.rmtree("build/wheelhouse", ignore_errors=True)
            shutil.rmtree(f"src/{PROJECT}.egg-info", ignore_errors=True)
            shutil.rmtree(".pytest_cache", ignore_errors=True)
            shutil.rmtree(".venv", ignore_errors=True)

            for pattern in ["*.py[co]", "__pycache__"]:
                _clean_rglob(pattern)


@nox.session(python=False, name="clean-checkpoints")
def clean_checkpoints(session):
    """Remove jupyter notebook checkpoint files."""
    for folder in _args_to_folders(session.posargs):
        with session.chdir(folder):
            _clean_rglob("*-checkpoint.ipynb")
            _clean_rglob(".ipynb_checkpoints")


@nox.session(python=False, name="clean-docs")
def clean_docs(session: nox.Session) -> None:
    """Clean up the docs folder."""
    if (PATH["build"] / "html").is_dir():
        with session.chdir(PATH["build"]):
            shutil.rmtree("html")

    if PATH["build"].is_dir():
        session.chdir(PATH["build"])
        if os.path.exists("html"):
            shutil.rmtree("html")


@nox.session(python=False, name="clean-ext")
def clean_ext(session: nox.Session) -> None:
    """Clean shared libraries for extension modules."""
    for folder in _args_to_folders(session.posargs):
        with session.chdir(folder):
            _clean_rglob("*.so")


@nox.session(python=False)
def nuke(session):
    """Run all clean sessions."""
    clean_checkpoints(session)
    clean_docs(session)
    clean(session)
    clean_ext(session)


@nox.session(name="list-wheels")
def list_wheels(session):
    print(os.linesep.join(sorted(_get_wheels(session))))


@nox.session(name="ci-targets")
def ci_targets(session):
    mode = (
        TestMode(session.posargs[0])
        if session.posargs
        else _select_mode(
            publish=os.environ.get("PUBLISH_TO") in {"pypi", "testpypi"},
            mode=os.environ.get("TEST_MODE"),
            is_draft=os.environ.get("DRAFT") == "true",
        )
    )

    identifiers = _get_wheels(session)

    test_identifiers = _select_identifiers(identifiers, mode=mode)
    notebook_identifiers = _select_identifiers(identifiers, mode=TestMode.DRAFT)
    build_identifiers = test_identifiers | notebook_identifiers

    named_targets = (
        ("build-targets", _identifiers_to_targets(build_identifiers)),
        ("notebook-targets", _identifiers_to_targets(notebook_identifiers)),
        ("test-targets", _identifiers_to_targets(test_identifiers)),
    )

    lines = [f"mode={mode}"] + [
        f"{name}={_format_targets(target)}" for name, target in named_targets
    ]

    print("\n".join(lines))


def _select_mode(
    publish: bool = False,
    mode: TestMode | str | None = None,
    is_draft: bool = False,
) -> TestMode:
    if publish:
        return TestMode.RELEASE

    if mode not in {"auto", None, ""}:
        return TestMode(mode)

    return TestMode.DRAFT if is_draft else TestMode.REVIEW


def _format_targets(
    targets: Iterable[Target],
    indent: int | None = None,
) -> str:
    if indent is not None:
        return "\n".join(
            [
                "[",
                ",\n".join([" " * indent + json.dumps(target) for target in targets]),
                "]",
            ]
        )
    return json.dumps(list(targets))


def _select_identifiers(
    identifiers: Iterable[str],
    mode: TestMode | str = TestMode.DRAFT,
) -> set[str]:
    mode = TestMode(mode)

    pythons = sorted({identifier[:5] for identifier in identifiers})

    oldest_python, newest_python = pythons[0], pythons[-1]
    python = pythons[-2]

    if mode == "draft":
        selected = {f"{oldest_python}-manylinux_x86_64"}
    elif mode == "review":
        selected = {
            f"{oldest_python}-manylinux_x86_64",
            f"{newest_python}-manylinux_x86_64",
            f"{python}-macosx_x86_64",
            f"{python}-win_amd64",
        }
    elif mode == "release":
        selected = set(identifiers)

    missing = sorted(selected - set(identifiers))
    if missing:
        raise ValueError(f"unavailable targets: {', '.join(missing)}")

    return selected


def _identifiers_to_targets(identifiers: Iterable[str]) -> list[Target]:
    targets = [_identifier_to_target(identifier) for identifier in identifiers]

    return sorted(targets, key=lambda target: (target["os"], target["python-version"]))


def _identifier_to_target(identifier: str) -> Target:
    runners = {
        "manylinux_x86_64": "ubuntu-latest",
        "manylinux_aarch64": "ubuntu-24.04-arm",
        "macosx_arm64": "macos-latest",
        "macosx_x86_64": "macos-15-intel",
        "win_amd64": "windows-2022",
    }

    py, platform = identifier.split("-", maxsplit=1)
    python = f"{py[2]}.{py[3:]}"
    return {"os": runners[platform], "python-version": python, "cibw-only": identifier}


def _get_wheels(session, platforms=None):
    platforms = ("linux", "macos", "windows") if platforms is None else platforms
    session.install("cibuildwheel==4.3.5")

    wheels = set()
    for platform in platforms:
        wheels |= set(
            session.run(
                "cibuildwheel",
                "--print-build-identifiers",
                "--platform",
                platform,
                silent=True,
            ).splitlines()
        )
    return wheels


def _args_to_folders(args):
    return [ROOT] if not args else [pathlib.Path(f) for f in args]


def _clean_rglob(pattern):
    for p in pathlib.Path(".").rglob(pattern):
        if PATH["nox"] in p.parents:
            continue
        if p.is_dir():
            p.rmdir()
        else:
            p.unlink()


@nox.session
def credits(session):
    """Update the various authors files."""
    from landlab.cmd.authors import AuthorsConfig

    config = AuthorsConfig()

    with open(".mailmap", "wb") as fp:
        session.run(
            "landlab", "--silent", "authors", "mailmap", stdout=fp, external=True
        )

    contents = session.run(
        "landlab",
        "--silent",
        "authors",
        "create",
        "--update-existing",
        external=True,
        silent=True,
    )
    with open(config["credits_file"], "w") as fp:
        print(contents, file=fp, end="")

    contents = session.run(
        "landlab", "--silent", "authors", "build", silent=True, external=True
    )
    with open(config["authors_file"], "w") as fp:
        print(contents, file=fp, end="")
