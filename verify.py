"""Reproduce the studies and verify the diagram offline."""
import difflib
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'probes'))
from draw_cycles import draw

CASES = (
    ('arithmetic/returns.py', 'results.txt'),
    ('probes/probe.py', 'checks.txt'),
    ('dynamics/check_dynamics.py', 'results.txt'),
    ('response/check_response.py', 'results.txt'),
    ('symmetry/check.py', 'results.txt'),
    ('surface/surface_check.py', 'surface_check.txt'),
    ('paths/check_paths.py', 'results.txt'),
    ('reference/check_reference.py', 'results.txt'),
    ('gauge/check_gauge.py', 'results.txt'),
    ('joint/check_joint.py', 'results.txt'),
    ('joint/check_rotor.py', 'rotor_results.txt'),
    ('joint/check_storage.py', 'storage_results.txt'),
    ('geometry/check_geometry.py', 'results.txt'),
    ('geometry/check_local.py', 'local_results.txt'),
    ('geometry/check_plane.py', 'plane_results.txt'),
    ('geometry/check_signal.py', 'signal_results.txt'),
    ('geometry/check_current.py', 'current_results.txt'),
    ('geometry/check_propagation.py', 'propagation_results.txt'),
    ('geometry/check_rays.py', 'rays_results.txt'),
    ('geometry/check_beam.py', 'beam_results.txt'),
    ('geometry/check_energy.py', 'energy_results.txt'),
    ('ambient/check_ambient.py', 'results.txt'),
    ('ambient/check_projector.py', 'projector_results.txt'),
    ('metric/check_metric.py', 'results.txt'),
    ('metric/check_reconstruction.py', 'reconstruction_results.txt'),
    ('metric/check_first_order.py', 'first_order_results.txt'),
    ('metric/check_beam.py', 'beam_results.txt'),
    ('metric/check_characteristics.py', 'characteristics_results.txt'),
    ('metric/check_probe.py', 'probe_results.txt'),
    ('metric/check_axial.py', 'axial_results.txt'),
    ('metric/check_gravity.py', 'gravity_results.txt'),
    ('metric/check_finite.py', 'finite_results.txt'),
    ('metric/check_light.py', 'light_results.txt'),
    ('metric/check_tail.py', 'tail_results.txt'),
    ('metric/check_interior.py', 'interior_results.txt'),
    ('metric/check_echo.py', 'echo_results.txt'),
    ('metric/check_angles.py', 'angles_results.txt'),
    ('metric/check_movie.py', 'movie_results.txt'),
    ('metric/check_section.py', 'section_results.txt'),
    ('metric/check_winding.py', 'winding_results.txt'),
    ('metric/check_crossing.py', 'crossing_results.txt'),
    ('metric/check_collision.py', 'collision_results.txt'),
    ('metric/check_event.py', 'event_results.txt'),
    ('metric/check_observers.py', 'observers_results.txt'),
    ('metric/check_parity.py', 'parity_results.txt'),
    ('metric/check_lines.py', 'lines_results.txt'),
    ('metric/check_inverse.py', 'inverse_results.txt'),
    ('metric/check_shear.py', 'shear_results.txt'),
    ('metric/check_cover.py', 'cover_results.txt'),
    ('metric/check_silent.py', 'silent_results.txt'),
    ('metric/check_wilson.py', 'wilson_results.txt'),
    ('metric/check_loss.py', 'loss_results.txt'),
    ('metric/check_smooth.py', 'smooth_results.txt'),
    ('metric/check_distance.py', 'distance_results.txt'),
    ('metric/check_area.py', 'area_results.txt'),
    ('metric/check_discard.py', 'discard_results.txt'),
    ('metric/check_pairs.py', 'pairs_results.txt'),
    ('metric/check_spins.py', 'spins_results.txt'),
    ('metric/check_rigidity.py', 'rigidity_results.txt'),
    ('metric/check_torus.py', 'torus_results.txt'),
    ('metric/check_remote.py', 'remote_results.txt'),
    ('metric/check_surface_probe.py', 'surface_probe_results.txt'),
    ('metric/check_scalar.py', 'scalar_results.txt'),
    ('metric/check_edge.py', 'edge_results.txt'),
    ('metric/check_clock.py', 'clock_results.txt'),
    ('metric/check_compass.py', 'compass_results.txt'),
    ('metric/check_mass.py', 'mass_results.txt'),
    ('metric/check_drift.py', 'drift_results.txt'),
    ('metric/check_both.py', 'both_results.txt'),
    ('metric/check_pulse.py', 'pulse_results.txt'),
    ('metric/check_nut.py', 'nut_results.txt'),
    ('metric/check_nine.py', 'nine_results.txt'),
    ('metric/check_sampling.py', 'sampling_results.txt'),
    ('metric/check_seven.py', 'seven_results.txt'),
    ('metric/check_window.py', 'window_results.txt'),
    ('metric/check_schedule.py', 'schedule_results.txt'),
    ('metric/check_choices.py', 'choices_results.txt'),
    ('metric/check_menu.py', 'menu_results.txt'),
    ('metric/check_locked.py', 'locked_results.txt'),
    ('metric/check_crossings.py', 'crossings_results.txt'),
    ('metric/check_transverse.py', 'transverse_results.txt'),
    ('metric/check_fibers.py', 'fibers_results.txt'),
    ('metric/check_null.py', 'null_results.txt'),
    ('metric/check_closed.py', 'closed_results.txt'),
    ('metric/check_geodesic.py', 'geodesic_results.txt'),
    ('metric/check_criterion.py', 'criterion_results.txt'),
    ('metric/check_rigid_base.py', 'rigid_base_results.txt'),
    ('metric/check_near.py', 'near_results.txt'),
    ('metric/check_horizon.py', 'horizon_results.txt'),
    ('metric/check_periodic.py', 'periodic_results.txt'),
    ('metric/check_singular.py', 'singular_results.txt'),
    ('metric/check_mean.py', 'mean_results.txt'),
    ('metric/check_harmonic.py', 'harmonic_results.txt'),
    ('metric/check_turn.py', 'turn_results.txt'),
    ('metric/check_one.py', 'one_results.txt'),
    ('metric/check_boost.py', 'boost_results.txt'),
    ('metric/check_ladder.py', 'ladder_results.txt'),
    ('metric/check_orbits.py', 'orbits_results.txt'),
    ('metric/check_phase.py', 'phase_results.txt'),
    ('metric/check_order.py', 'order_results.txt'),
    ('metric/check_select.py', 'select_results.txt'),
    ('metric/check_uniform.py', 'uniform_results.txt'),
    ('metric/check_early.py', 'early_results.txt'),
    ('metric/check_sparse.py', 'sparse_results.txt'),
    ('metric/check_transport.py', 'transport_results.txt'),
    ('metric/check_detune.py', 'detune_results.txt'),
    ('metric/check_spectrum.py', 'spectrum_results.txt'),
    ('metric/check_words.py', 'words_results.txt'),
    ('metric/check_pell.py', 'pell_results.txt'),
    ('metric/check_design.py', 'design_results.txt'),
    ('metric/check_tests.py', 'tests_results.txt'),
    ('metric/check_gap.py', 'gap_results.txt'),
    ('metric/check_angle.py', 'angle_results.txt'),
    ('metric/check_tilt.py', 'tilt_results.txt'),
    ('metric/check_feedback.py', 'feedback_results.txt'),
    ('metric/check_cosmology.py', 'cosmology_results.txt'),
    ('extension/check_extension.py', 'results.txt'),
)

def main():
    if not __debug__ or sys.version_info < (3, 9):
        raise SystemExit('Use Python 3.9+ without -O.')
    for name, output in CASES:
        script = ROOT / name
        expected = script.with_name(output).read_text(encoding='utf-8')
        got = subprocess.run([sys.executable, '-I', '-B', str(script)],
                             cwd=script.parent, text=True, stdout=subprocess.PIPE,
                             check=True).stdout
        if got.splitlines() != expected.splitlines():
            print(''.join(difflib.unified_diff(expected.splitlines(True),
                                               got.splitlines(True))))
            raise SystemExit('Unexpected output from '+name)
        print('PASS', name)
    assert draw()==(ROOT/'probes/cycles.svg').read_text(encoding='utf-8')
    print('PASS probes/cycles.svg')

if __name__ == '__main__':
    main()
