"""Brace sub/superscripted commands (k_\\mathrm BT -> k_{\\mathrm{B}}T) so that the
Markdown math compiles in LaTeX (PDF) as well as in MathJax (HTML)."""
import re
_C = r'(?:mathrm|mathcal|mathbf|mathsf|mathit|operatorname|text|textrm|boldsymbol|bm|bar|tilde|hat|dot|ddot|vec|overline|widetilde|widehat)'
_P1 = re.compile(r'([_^])(\\' + _C + r'\{[^{}]*\})')
_P2 = re.compile(r'([_^])\\(' + _C + r')\s?([A-Za-z0-9])')


def fix(s):
    return _P2.sub(r'\1{\\\2{\3}}', _P1.sub(r'\1{\2}', s))
