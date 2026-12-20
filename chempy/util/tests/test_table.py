# -*- coding: utf-8 -*-

import shutil
import subprocess
import tempfile

import pytest


from chempy.util.table import (
    render_tex_to_pdf,
    rsys2pdf_table,
    rsys2table,
    rsys2tablines,
)
from .test_graph import _get_rsys
from ..testing import skipif


try:
    pdflatex_missing = subprocess.call(["pdflatex", "--version"]) != 0
except OSError:
    pdflatex_missing = True


def test_rsys2tablines():
    assert rsys2tablines(_get_rsys(), tex=False) == ["1 & 2 A & -> & B & 3 & - & None"]


def test_rsys2table():
    assert rsys2table(_get_rsys()) == (
        r"""
\begin{table}
\centering
\label{tab:none}
\caption[None]{None}
\begin{tabular}{lllllll}
\toprule
Id. & Reactants &  & Products & {Rate constant} & Unit & Ref \\
\midrule
1 & \ensuremath{2 \boldsymbol{A}} & \ensuremath{\rightarrow} &"""
        + r""" \ensuremath{\boldsymbol{B}} & \ensuremath{3} & \ensuremath{-} & None \\
\bottomrule
\end{tabular}
\end{table}"""
    )


@pytest.mark.parametrize("longtable", (True, False))
@skipif(pdflatex_missing, reason="latex not installed? (pdflatex command missing)")
def test_rsys2pdf_table(longtable):
    rsys = _get_rsys()
    tempdir = tempfile.mkdtemp()
    try:
        rsys2pdf_table(rsys, tempdir, longtable=longtable)
    finally:
        shutil.rmtree(tempdir)


@pytest.mark.skipif(
    pdflatex_missing, reason="latex not installed? (pdflatex command missing)"
)
def test_rsys2pdf_table_no_output_dir():
    rsys = _get_rsys()
    rsys2pdf_table(rsys, save=False)


def test_rsys2table_custom_template_dict():
    rsys = _get_rsys()
    custom = {"short_cap": "Short", "long_cap": "Long caption", "label": "custom"}
    rendered = rsys2table(rsys, table_template_dict=custom)
    assert r"\label{tab:custom}" in rendered
    assert r"\caption[Short]{Long caption}" in rendered
    assert r"\begin{tabular}{lllllll}" in rendered
    assert custom == {
        "short_cap": "Short",
        "long_cap": "Long caption",
        "label": "custom",
    }
    assert rsys2table(rsys, table_template_dict=custom) == rendered
    with pytest.raises(KeyError):
        rsys2table(rsys, table_template_dict={"body": "already set"})


@pytest.mark.parametrize(
    ("save", "expected_tex", "expected_pdf"),
    [
        ("step.pdf", "step.tex", "step.pdf"),
        ("proof.pdf", "proof.tex", "proof.pdf"),
        ("grid.pdf", "grid.tex", "grid.pdf"),
        ("pdf.pdf", "pdf.tex", "pdf.pdf"),
        ("report.pdf", "report.tex", "report.pdf"),
        (True, "output.tex", "output.pdf"),
    ],
)
def test_rsys2pdf_table_tex_filename_and_template_dict(
    monkeypatch, save, expected_tex, expected_pdf
):
    captured = []

    def _fake_render(contents, texfname, pdffname, output_dir, save_arg):
        captured.append((contents, texfname, pdffname, output_dir, save_arg))
        return pdffname

    monkeypatch.setattr("chempy.util.table.render_tex_to_pdf", _fake_render)
    rsys = _get_rsys()
    custom = {"usepkg": r"\usepackage{custom}"}
    result = rsys2pdf_table(rsys, doc_template_dict=custom, save=save)
    assert result == expected_pdf
    assert custom == {"usepkg": r"\usepackage{custom}"}
    contents, texfname, pdffname, output_dir, save_arg = captured[-1]
    assert texfname == expected_tex
    assert pdffname == expected_pdf
    assert output_dir is None
    assert save_arg == save
    assert r"\usepackage{custom}" in contents
    assert r"\begin{tiny}" in contents
    assert r"\end{tiny}" in contents
    assert rsys2pdf_table(rsys, doc_template_dict=custom, save=save) == expected_pdf
    with pytest.raises(KeyError):
        rsys2pdf_table(rsys, doc_template_dict={"table": "already set"})


def test_render_tex_to_pdf_copies_to_new_save_path(monkeypatch, tmp_path):
    build_dir = tmp_path / "build"
    build_dir.mkdir()
    dest = tmp_path / "out" / "step.pdf"
    dest.parent.mkdir()

    class _FakePopen:
        def __init__(self, cmds, cwd, stdout, stderr):
            tex_file = cmds[-1]
            assert tex_file == "step.tex"
            (build_dir / "step.pdf").write_bytes(b"%PDF-fake")

        def wait(self):
            return 0

    monkeypatch.setattr("chempy.util.table.subprocess.Popen", _FakePopen)
    pdfpath = render_tex_to_pdf(
        "tex content", "step.tex", "step.pdf", str(build_dir), str(dest)
    )
    assert dest.read_bytes() == b"%PDF-fake"
    # Calling again when save points to the same file must not raise SameFileError.
    assert (
        render_tex_to_pdf(
            "tex content", "step.tex", "step.pdf", str(build_dir), pdfpath
        )
        == pdfpath
    )
