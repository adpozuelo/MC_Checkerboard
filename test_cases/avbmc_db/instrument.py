"""Add forced draws and a pre-acceptance snapshot to build-directory copies."""
import re
import sys
from pathlib import Path


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"Expected one occurrence of {old!r}")
    return text.replace(old, new)


def instrument(text):
    start = text.index("   Subroutine attempt_avbmc_pair_moves(")
    end = text.index("   End Subroutine attempt_avbmc_pair_moves", start)
    attempt = text[start:end]
    if attempt.count("Call Random_number(u)") != 6:
        raise ValueError("Unexpected scalar RNG call sequence")
    attempt = attempt.replace("Call Random_number(u)", "Call probe_draw(u)")
    attempt = replace_once(
        attempt,
        "            Call avbmc_random_quaternion(orientations(:,m))\n"
        "            Call calc_single_particle_energy(j, positions(:,m), energies(m), overlap, orientations(:,m))",
        "            If (probe_forced) positions(:,m) = probe_position\n"
        "            Call avbmc_random_quaternion(orientations(:,m))\n"
        "            Call calc_single_particle_energy(j, positions(:,m), energies(m), overlap, orientations(:,m))",
    )
    attempt = replace_once(
        attempt,
        "         If (u >= Min(1.0_dkind,a)) Cycle",
        """         If (probe_forced) Then
            probe_route = [kernel,t,direction,j]
            probe_y = graph_y
            probe_ratio = proposal_ratio
            probe_a = a
            probe_lists = [ni,no]
            Cycle
         End If
         If (u >= Min(1.0_dkind,a)) Cycle""",
    )
    text = text[:start] + attempt + text[end:]
    return replace_once(
        text,
        "END MODULE mod_avbmc",
        """! Probe-only inputs and outputs are declared above CONTAINS.
   Subroutine probe_draw(u)
      Real(wp), Intent(Out) :: u
      If (probe_forced) Then
         probe_draw_count = probe_draw_count+1
         u = probe_draws(probe_draw_count)
      Else
         Call Random_number(u)
      End If
   End Subroutine
END MODULE mod_avbmc""",
    ).replace(
        "\nCONTAINS\n",
        """
   Logical :: probe_forced = .False.
   Integer :: probe_draw_count, probe_route(4), probe_lists(2)
   Real(wp) :: probe_draws(6), probe_position(3)
   Real(dkind) :: probe_ratio, probe_a
   Type(avbmc_graph) :: probe_y
CONTAINS
""",
        1,
    )


source, output = map(Path, sys.argv[1:])
text = instrument(source.read_text())
if text.count("coords(:)") != 3:
    raise ValueError("Expected three coordinate dummies to test")
fixed = text.replace("coords(:)", "coords(0:)")
for label, module in (("original", text), ("fixed", fixed)):
    (output / f"avbmc_{label}_4.f90").write_text(module)
    unbiased, changed = re.subn(r"(:: avbmc_geometry_bias = )4\.0_wp", r"\g<1>0.0_wp", module)
    if changed != 1:
        raise ValueError("Expected production geometry bias to be 4")
    (output / f"avbmc_{label}_0.f90").write_text(unbiased)

definitions = (source.parent / "Definitions.cuf").read_text()
definitions, count = re.subn(
    r"^MODULE potential\b.*?^END MODULE potential\b",
    "MODULE potential\n   use set_precision\n   real(wp) :: rangepp\nEND MODULE potential",
    definitions,
    flags=re.IGNORECASE | re.MULTILINE | re.DOTALL,
)
if count != 1:
    raise ValueError("Expected one potential module")
(output / "definitions.f90").write_text(definitions)
