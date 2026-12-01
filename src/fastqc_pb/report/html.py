"""Self-contained HTML report."""

from __future__ import annotations

from fastqc_pb.types import ModuleResult


def render_html(results: list[ModuleResult], filename: str) -> str:
    """Render a single, self-contained HTML page.

    Nothing is loaded from outside the page (no external ``src=`` / ``href=``): plots are
    inline SVG or base64 PNG and CSS is inline. Requirements, which tests/test_html.py checks:

    * a summary list with each module's name and status, linking to ``#M{index}``;
    * one ``<section id="M{index}">`` per module containing its name and a status class
      ``status-pass`` / ``status-warn`` / ``status-fail``;
    * Basic Statistics as an HTML table whose rows are written exactly like
      ``<tr><td>File type</td><td>Conventional base calls</td></tr>`` (the nf-core
      fastqc module test greps for this string);
    * a plot for each module except Basic Statistics and Overrepresented sequences
      (which are tables).

    Use Jinja2 for the template (``report/templates/``) and matplotlib for the plots.

    Parameters
    ----------
    results : list of ModuleResult
        Module results in output order.
    filename : str
        Input file name, shown in the page title and header.

    Returns
    -------
    html : str
        The complete HTML document.
    """
    raise NotImplementedError
