"""Builds the group-meeting deck from the figures of make_figs.py (Claude, 10 Dec 2026).

    uv run --with python-pptx python talk_2026-12/build_deck.py            -> talk_2026-12/OCT_flow_decorrelation_Dec2026.pptx
    python talk_2026-12/build_deck.py --preview                            -> talk_2026-12/preview/slide_XX.png (matplotlib mock-up of the layout)

Every figure and equation is placed as an SVG (vector; in PowerPoint: right click, Convert to Shape, to edit) with a PNG
fallback for viewers without SVG support. The same files are in figs/ (text as outlines) and figs_text/ (text as text)."""
import os, sys, textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = f'{HERE}/OCT_flow_decorrelation_Dec2026.pptx'
BLUE, ORANGE, INK, GREY, PALE, NAVY = '257DE0', 'F47230', '191919', '666666', 'EEF1F5', '0E2F5C'
SW, SH = 13.333, 7.5


def T(x, y, w, h, paras, size=16, color=INK, bullets=False, bold=False, align='l'):
    return dict(x=x, y=y, w=w, h=h, paras=paras if isinstance(paras, list) else [paras], size=size, color=color, bullets=bullets, bold=bold, align=align)


def card(x, y, w, h, head, items):
    return dict(x=x, y=y, w=w, h=h, head=head, items=items)


S = [
    dict(title='Flow profiles in blood from OCT decorrelation under multiple scattering', dark=True,
         texts=[T(0.9, 4.3, 11.5, 0.6, 'Models, validation against a coherence-gated Monte Carlo, and what is still open', 20, 'CADCFC'),
                T(0.9, 6.3, 11.5, 0.5, 'Gijs van Soest  |  group meeting, December 2026', 14, 'CADCFC')],
         notes='Overview: problem, models, approach, results so far, open questions.'),
    dict(title='Aim: the flow profile across an artery, measured from an OCT catheter', imgs=[('geometry', 0.5, 1.5, 12.3, 5.5)],
         notes='The beam crosses the lumen; blood flows across the beam. Inputs from prior imaging: lumen width 0.5 to 3 mm, and the attenuation coefficient of the wall as OCT measures it '
               '(Lambert-Beer fit), 2 to 15 /mm. That attenuation is not the scattering coefficient of the wall: the relation depends on the wall phase function and on multiple scattering. '
               'Wanted: v(z) to about 2 mm depth from the decorrelation g(Z, tau) of successive A-lines.'),
    dict(title='Single scattering: the decorrelation rate is the speed over the beam radius',
         imgs=[('eq_g', 0.6, 1.5, 4.9, 1.3), ('eq_single', 6.0, 1.5, 6.8, 1.3), ('single', 0.5, 3.1, 12.3, 3.9)],
         notes='G(Z, tau) = <i(t) i*(t + tau)>, g = G / G(0). In this deck g is always the correlation function; the anisotropy of scattering is written as the mean cosine. '
               'One scatterer crossing a Gaussian beam of 1/e^2 radius w: Gaussian decay, 1/tau_c = v / w. With w = 30 um and 5 mm/s the 1/e lag is 6 ms.'),
    dict(title='In blood the measured rate is 10 to 60 times the single-scattering rate', imgs=[('enhance', 0.5, 1.5, 12.3, 5.5)],
         notes='Gated Monte Carlo, Poiseuille flow, 5 mm/s maximum, 2 mm channel, nothing below the channel. Rate at 1/e of |g|. Blood: 13 times at 0.1 mm, 34 at 0.5 mm, 43 at 1 mm, 63 at 1.5 mm. '
               'PS spheres at 5 /mm: 5 times at 0.5 mm, 11 at 1 mm. The rate no longer follows the local speed.'),
    dict(title='Why: every scattering event in moving blood adds a Doppler shift',
         imgs=[('paths', 0.4, 1.4, 6.2, 5.7), ('eq_paths', 6.7, 1.8, 6.2, 1.3), ('eq_shear', 6.7, 3.5, 6.2, 1.1)],
         texts=[T(6.7, 5.1, 6.1, 1.6, 'Uniform flow cancels along a path (apart from beam transit). The signal is the shear rate v′(z), accumulated over all depths the path visits.', 17)],
         notes='Omega_gamma: Doppler frequency of path gamma; q_e momentum transfer at event e; s-hat the unit direction of a leg. Summation by parts: in and out directions are along z and the flow is transverse, '
               'so only velocity differences between events remain. A forward event with a deflection of 0.3 rad shifts by about 2 v per um; beam transit is 0.05 v per um.'),
    dict(title='Five models, increasing in physics and in cost', imgs=[('models', 0.5, 1.5, 12.3, 5.5)],
         notes='Single scattering: closed form. EHF: extended Huygens-Fresnel, paraxial, forward multiple scattering with the real phase function. Correlation diffusion (model D): diffusion in path length with '
               'a shear absorption; no beam, and a local closure for the phase. CTE: correlation transfer, a transport equation for the field correlation, all angles and orders, deterministic. '
               'Gated MC: the validation standard, noisy, hours per profile.'),
    dict(title='Gated Monte Carlo: the reference for every model', imgs=[('mc_ref', 0.5, 1.5, 7.4, 5.3)],
         texts=[T(8.4, 1.9, 4.5, 4.6, ['Photon walks with the real phase function', 'Doppler phase per path; coherence gate on path length; confocal detection',
                                      '10 million photons, 1.6 GPU-hours per case', 'Gates every 5 µm to 6 mm', 'Noise in the second moment: 0.1 % per 50 µm bin'], 16, bullets=True)],
         notes='Checked against the analytic single-scattering signal (1 %) and the EHF where it holds. Cases: blood with five flow profiles and three backdrops, PS spheres of 5 um at 5 and 10 /mm.'),
    dict(title='Media: blood and polystyrene spheres differ most in backscatter', imgs=[('phasefn', 0.5, 1.45, 12.3, 4.8)],
         texts=[T(0.6, 6.45, 12.1, 0.6, 'Backscatter 4πp(180°): PS spheres 0.04, blood 0.011 (α = 0.49) or 0.0013 (α = 1.7). Mean cosine: blood 0.96, PS 5 µm 0.89.', 15, GREY)],
         notes='PS spheres: Mie, n = 1.574 in n = 1.326, 2 % size spread. Blood: Gegenbauer-kernel phase function, mean cosine 0.96, 35 /mm; formula and the two exponents on the next slide.'),
    dict(title='Test cases: flow profiles, backdrops, and two phase functions for blood',
         imgs=[('profiles', 0.5, 1.45, 5.6, 3.65), ('backdrops', 0.5, 5.2, 5.6, 1.9), ('eq_gk', 6.5, 1.5, 6.4, 0.8)],
         texts=[T(6.5, 2.55, 6.3, 3.5, ['α = 1/2 is Henyey-Greenstein. Both blood variants have mean cosine 0.96 and 35 /mm; α sets the wings and the backscatter',
                                       'α = 0.49: washed cells at rest, 514 nm (Hammer 2001). Used in every MC run so far',
                                       'α = 1.7: flowing whole blood, haematocrit 42 % (Friebel 2006). Backscatter 8 times lower',
                                       'Model and MC share the phase function, so their agreement cannot tell which α is right: the model is run for both'], 15, bullets=True),
                T(6.5, 6.25, 6.3, 0.85, 'Profiles: Poiseuille, two skewed, one blunt (2 mm wide, 5 mm/s), and a 1 mm channel at 10 mm/s.', 14, GREY)],
         notes='GK: Gegenbauer kernel (Reynolds-McCormick) phase function; eta is fixed by the mean cosine. Hammer, Yaroslavsky, Schweitzer, Phys. Med. Biol. 46, N65 (2001): alpha 0.49 with mean cosine 0.972 at 514 nm. '
               'Friebel, Roggan, Mueller, Meinke, J. Biomed. Opt. 11, 034021 (2006): flowing blood, haematocrit 42 %; the value alpha = 1.7 is from my reading of that paper in an earlier session, check before quoting. '
               'Backdrops: nothing below the channel (index-matched, called matched in the files), blood at rest with 35 /mm, scatterers at rest with 17.5 /mm (same phase function).'),
    dict(title='EHF: every layer is a moving phase screen that decorrelates a pair of fields',
         imgs=[('ehf_sketch', 0.4, 1.45, 5.7, 3.1), ('eq_ehf1', 6.4, 1.55, 6.5, 0.67), ('eq_ehf2', 6.4, 2.57, 6.5, 0.66), ('eq_ehf3', 6.4, 3.58, 6.5, 0.55), ('eq_ehf4', 6.4, 4.48, 6.5, 0.67)],
         texts=[T(0.4, 4.75, 5.8, 2.6, ['The two fields drawn as rays, the double pass unfolded. Their separation runs linearly from ξ at the surface to the displacement of the plane at Z, and continues to the surface',
                                      'The 2: summing over positions on the plane ties the in and out separations at the surface; their mean is the displacement of the plane',
                                      'W: coherence of the pair after all screens; B: the same for the Gaussian beam alone (focus, curvature); Γ: coherence left by layer l'], 14, bullets=True),
                T(6.4, 5.50, 6.5, 0.6, 'b: Hankel transform of the phase function; paraxial, small angles only', 14, GREY)],
         notes='Extended Huygens-Fresnel with independent in and out screens: each layer l of thickness dz is a phase screen moved by v_l tau. G correlates the field at t with the field at t + tau. '
               'xi is the transverse separation of that pair at the surface (z = 0); at the backscattering plane the pair must meet the same scatterers, which moved by v(Z) tau, so the separation there is x_d. '
               'In between the separation is linear in z (paraxial), and rho_l is that separation plus the shift of layer l. The integral over the position on the plane gives a delta function that sets the separation of the out pair '
               'at the surface to 2 x_d - xi: a straight line through the unfolded double pass. xi is the only integration variable left. '
               'B(xi) = exp[-a xi^2 / 4 - |c xi - u|^2 / (4 a)] with a, c from the beam (waist 30 um, focus 1 mm) and u = k x_d / Z. b is fitted by 20 Gaussians (ehf_fast.py). The prefactor (k / 2 pi Z)^2 is left out.'),
    dict(title='EHF: rate right near the surface, Doppler variance off by 25 % to a factor 2.4', imgs=[('ehf', 0.5, 1.5, 12.3, 4.3)],
         texts=[T(0.6, 6.0, 12.1, 1.2, ['Blood, 2 mm channel, 5 mm/s. The 1/e rate is 1 % high at 100 µm and 36 % at 800 µm',
                                        'The sign of the error depends on the profile, so it cannot be calibrated away. Kept for the shallowest gates and for weakly scattering geometries'], 15, bullets=True)],
         notes='Doppler variance of the EHF over the MC: 1.28 at 100 um to 2.4 at 800 um (Poiseuille); 1/e rate 1 % high at 100 um, 36 % at 800 um.'),
    dict(title='Correlation diffusion (model D): shear acts as an absorption',
         imgs=[('eq_md1', 0.5, 1.5, 5.7, 0.9), ('eq_md2', 0.5, 2.6, 5.7, 0.9), ('modeld', 6.4, 1.5, 6.5, 4.6)],
         texts=[T(0.5, 3.8, 5.6, 3.3, ['U: correlation density; diffusion in path length L, the gate reads U at L = 2 Z', 'The shear term is the diffusing-wave result for shear flow, with the local shear rate',
                                      'Exact for free walks in uniform shear (ratio 1.01)', 'For detected paths the term is 1.6 to 1.8 times too large'], 15, bullets=True),
                T(6.4, 6.25, 6.5, 0.8, 'Detection conditions the directions of a path (in along z, out along z); a local term cannot know that.', 14, GREY)],
         notes='l_2 = 366 um for the blood phase function (second Legendre moment 0.922); mu_s (1 - mean cosine) = 1.4 /mm. References as cited in results_modelD/SUMMARY_modelD.md: '
               'Wu, Pine, Chaikin, Huang, Weitz, JOSA B 7, 15 (1990), doi 10.1364/JOSAB.7.000015; Boas and Yodh, JOSA A 14, 192 (1997). Figure: slab MC with broad detection, detected paths of 8 to 12 mm; '
               'variance of the Doppler frequency split exactly over depth bins, against the local formula times the MC path length per bin. Total 1.82 (nothing below) and 1.61 (blood at rest below).'),
    dict(title='EHF plus diffusion leaves the middle of the channel uncovered', imgs=[('hybrid', 0.5, 1.5, 12.3, 4.5)],
         texts=[T(0.6, 6.2, 12.1, 0.95, 'The EHF leaves the 5 % band at 0.3 to 0.5 mm; diffusion reaches it only beyond 2.5 mm, and there by two errors of 30 to 60 % that cancel. '
                                        'The far half of the channel is read by the gates in between.', 15, GREY)],
         notes='Rate at 1/e over the gated MC. EHF: gates 100 to 800 um (results_cte/compare_shallow.md). Model D: means per depth band (results_modelD/compare_d.md). With blood at rest below, model D is within 3 to 5 % '
               'from 3 mm, but its phase variance is 1.6 times too large and its path share in the channel too small: a cancellation, not a validation. Hence a model at transport level: the transfer equation.'),
    dict(title='Correlation transfer 1: radiative transfer for the field correlation',
         imgs=[('eq_field', 0.5, 1.4, 7.9, 0.7), ('eq_wigner', 0.5, 2.15, 7.9, 0.75), ('eq_event', 0.5, 3.0, 9.0, 0.7), ('eq_cte', 0.5, 3.8, 12.3, 0.85), ('cte_terms', 0.5, 4.75, 12.3, 1.8),
               ('eq_detect', 0.5, 6.65, 6.3, 0.6)],
         texts=[T(8.6, 1.35, 4.4, 1.7, ['Two points give the direction, two optical frequencies the path length L (the coherence gate), two times the lag τ', 'Second order in the field: OCT detects the field itself'], 13, bullets=True),
                T(7.2, 6.7, 5.7, 0.5, 'Dougherty, Ackerson, Reguigui, Dorri-Nowkoorani, JQSRT 1994', 12, GREY)],
         notes='C: mutual coherence of the scattered field at mid-point r, separation rho, between two optical frequencies (wavenumbers k plus and minus half Delta k) and two times. Transform over the separation: direction s; transform over the frequency difference: path length L (time of flight; the OCT source is broadband and the reference arm selects L = 2 n Z_g within the coherence length). I is the radiance per unit path length of the correlation; at tau = 0 the ordinary time-resolved specific intensity. Two time scales: time of flight (picoseconds, L) and flow (lag tau, micro- to milliseconds); the medium is frozen during a flight. No intensity (fourth-order) correlation and no Siegert relation are needed. '
               'Ladder approximation (scatterers far apart compared with the wavelength): both fields visit the same scatterers in the same order, so I obeys radiative transfer, and each event multiplies '
               'by the phase the scatterer displacement v tau puts between the two fields. s_i: direction before the event, s: after. L: path length, kept as a variable because the coherence gate selects it. '
               'M: the confocal detection mode. Reference: J. Quant. Spectrosc. Radiat. Transfer (1994), doi 10.1016/0022-4073(94)90037-X.'),
    dict(title='Correlation transfer 2: only the shear enters; solved without sampling',
         imgs=[('eq_subst', 0.5, 1.35, 12.3, 0.7), ('eq_laplace', 0.5, 2.1, 9.0, 0.75), ('eq_trans', 0.5, 2.95, 11.6, 0.65), ('cte_solve', 0.5, 3.7, 12.3, 1.95), ('eq_omega', 0.5, 5.75, 4.4, 0.65),
               ('eq_moments', 5.3, 5.75, 7.5, 0.65), ('eq_brom', 0.5, 6.5, 7.0, 0.8)],
         texts=[T(7.9, 6.6, 5.0, 0.6, 'Bromwich line: FFT over the imaginary part of u', 14, GREY)],
         notes='The substitution moves the Doppler phase from the scattering kernel to the flight between events: along a ray the phase changes only through v prime (z). '
               'Then Laplace transform in path length (variable u: the equation becomes stationary, u acts as an extra absorption) and Fourier transform in the lateral position (wavenumber kappa, which carries the beam and the confocal weight). The gate is recovered by the inverse Laplace transform along the line u = sigma + i omega (Bromwich), an FFT in practice: period T in path length, sigma = 12 / T, Gaussian window (smoothing of 50 to 200 um in path length). '
               'omega: Doppler frequency gained per unit path; Omega: its integral along the path. Small lags: moments of Omega by repeated solves of the tau = 0 problem.'),
    dict(title='Correlation transfer 3: whole curves from a Krylov space in the lag',
         imgs=[('eq_kry1', 0.5, 1.4, 8.0, 0.65), ('eq_kry2', 0.5, 2.2, 12.3, 0.75), ('eq_kry3', 0.5, 3.1, 12.3, 0.7), ('series', 8.2, 3.95, 4.7, 3.2)],
         texts=[T(0.5, 4.2, 7.4, 2.9, ['L0: transport operator at zero lag; ω: Doppler frequency gained per unit path', 'Each new vector A^n F0 costs one transport solve, as each moment did',
                                       'The power series cancels once g has dropped; the least-squares solution in the same space does not', 'One space serves all lags; its size grows with the largest lag'], 15, bullets=True)],
         notes='Arnoldi basis V_m with A V_m = V_(m+1) H_m; for every lag the small problem min | beta e_1 - (1 - i tau H_m) y | (minimal residual), beta the norm of F_0; the residual is the convergence measure '
               '(tolerance 1e-8, because the Bromwich inversion amplifies errors). Mean over the direction of kappa relative to the flow by quadrature (two directions are enough at lags to 0.25 ms; beyond 0.5 ms four are needed, found 14 Dec). About 10 core-hours per profile with the lean sets.'),
    dict(title='Small lags: the Doppler variance is a quadratic form in the shear rate',
         imgs=[('eq_quad1', 0.5, 1.5, 6.0, 0.75), ('eq_quad2', 0.5, 2.5, 6.3, 0.8), ('kernel_map', 7.0, 1.4, 5.9, 2.2), ('eq_quad3', 0.5, 3.75, 11.5, 0.8)],
         texts=[T(0.5, 4.85, 12.3, 2.4, ['Doppler variance: the second moment of Ω, from g = 1 − ½ (second moment) τ². Ω is linear in v′, so it is quadratic in v′',
                                        'K(z1, z2): how shear at two depths jointly adds to the Doppler variance at gate Z. Set by medium and beam, not by the flow (maps above)',
                                        'B: 93 cubic B-splines of depth, knots every 25 to 50 µm; c: their coefficients, the unknowns of a fit',
                                        'K comes from the adjoint transfer solution, once per medium (core-hours). After that a profile gives its moments in milliseconds'], 15, bullets=True)],
         notes='G_0: gate signal at zero lag. The matrix K(Z_g) is the continuous kernel integrated against the basis functions. The fits use a coarser spline of v prime (knots every 200 um) projected on the 93 functions. '
               'Maps: kernel of three gates, reconstructed from the matrices; positive throughout, concentrated near z_1 = z_2 (directions decorrelate over about 0.4 mm of path) and at depths above the gate.'),
    dict(title='One kernel, any profile and any width: check against the Monte Carlo', imgs=[('kernel_check', 0.5, 1.5, 7.0, 5.5)],
         texts=[T(7.9, 1.9, 5.0, 4.6, ['Lines: kernel at the true profile; circles: gated MC', 'A channel of width D is a profile with zero shear beyond D',
                                      'Gates above the far wall see neither the width nor what lies below', 'Below the wall the kernel is that of blood at rest (35 /mm)'], 16, bullets=True)],
         notes='Blood, 2 mm channel, four profiles, nothing below the channel in these four MC runs. One kernel of a 3.5 mm blood slab serves every width.'),
    dict(title='Observables: Doppler variance at small lags, lag at 1/e, or the whole curve',
         imgs=[('observables', 0.5, 1.5, 6.8, 5.5), ('eq_curve', 7.6, 1.7, 5.2, 0.9)],
         texts=[T(7.6, 3.0, 5.3, 3.9, ['Doppler variance: exact kernel; needs lags where 1 − g < 0.1', 'Lag at 1/e: robust, but depends on the shape of the curve',
                                      'Whole curve: needed for fast flow, when few lags fall before g drops', 'A Gaussian shape fails between 0.3 and 1.5 mm, differently per profile'], 16, bullets=True)],
         notes='Fit model for whole curves: g = Phi(y), with the second moment from the kernel and the shape Phi from transfer solves at finite lag at a reference profile; '
               'an outer iteration recomputes the shapes at the estimate.'),
    dict(title='Approach: validate against the Monte Carlo, medium by medium', imgs=[('matrix', 0.5, 1.5, 7.6, 5.3)],
         texts=[T(8.5, 1.9, 4.4, 4.6, ['Forward: model at the true profile against the MC', 'Inverse: fit the MC data, score against the true profile only',
                                      'Blood: five profiles; nothing below the channel, or scatterers at rest below', 'PS spheres: the media of the first experiments, about 10 mm/s'], 16, bullets=True)],
         notes='Filled: done; light: partly done. PS whole curves: run for all gates, agree from 0.9 mm; the shallow gates must be redone with four wavevector directions (slide on PS). Blood at alpha 1.7: MC, moments and whole curves done for Poiseuille, no profile retrieval yet. PS 4 um: early runs with EHF fits. The results that follow say on each slide which backdrop the data had.'),
    dict(title='Result: the CTE Doppler variance deviates 0.2 to 0.6 % on average from the MC', imgs=[('forward', 0.5, 1.5, 12.3, 4.7)],
         texts=[T(0.6, 6.45, 12.1, 0.6, 'Eight cases, one kernel. 1 % low at 100 µm (no beam-transit term); up to 1.5 % high at 0.6 to 1.1 mm; 1 to 2 % low from 0.5 mm below the wall.', 15, GREY)],
         notes='Blood, kernel of the 3.5 mm slab evaluated at the true profiles. Band: plus and minus 1 %. Mean absolute deviation per case 0.23 to 0.62 %. Without a backdrop the comparison stops at the wall.'),
    dict(title='Result: whole curves agree within 1 % in lag down to g = 0.5', imgs=[('curves', 0.5, 1.5, 12.3, 4.8)],
         texts=[T(0.6, 6.5, 12.1, 0.6, 'Right: the lag at which a curve crosses g = 0.9, 0.5 or 0.1, model over MC, for every gate. Within 0.7 % at 0.9 to 0.5; 1 to 3 % at 0.1 at the shallow gates (not the ordinates).', 15, GREY)],
         notes='Transfer equation at finite lag, blood, Poiseuille and skewexp, nothing below the channel. The tail at the shallow gates is not an ordinate effect: 48 against 32 ordinates (skewexp) agree within 0.05 % at levels 0.9 to 0.3 and 0.4 % at 0.1 from 300 um. Nor the solver tolerance (PS media, 1e-5 against 1e-8: crossing lags unchanged to 0.01 %). For PS at 5 /mm a deficit beyond 0.5 ms came from the mean over the direction of the transverse wavevector: two directions are too few at long lags, four remove most of it (14 Dec). Whether that also explains the tail in blood is not tested yet.'),
    dict(title='Result: retrieved profiles within about 1 % of the peak speed',
         imgs=[('eq_fit', 0.6, 1.45, 6.4, 1.25), ('inversion', 0.5, 3.0, 12.3, 4.0)],
         texts=[T(7.5, 1.5, 5.3, 1.3, 'Seven MC cases, gates to 5.5 mm: mean error 0.2 / 0.2 / 0.7 / 1.1 % of the maximum speed per 0.5 mm band, worst −3.2 %', 16)],
         notes='Second moments of the MC per 50 um gate bin against the kernel of the 2 mm channel (each backdrop with its own kernel); spline of the shear rate with knots every 200 um and a smoothness penalty. '
               'Numbers under each panel: median error per 0.5 mm band, blue without backdrop, orange with blood at rest below. The moments leave two branches beyond the velocity maximum; the penalty selects the smooth one. '
               'Deepest gate used 0.75 / 2 / 3 / 5.5 mm: far-half error 5.8 and 8.6 % / 0.8 and 0.6 % / 0.7 and 0.9 % / 0.7 and 1.1 %.'),
    dict(title='Backdrop: invisible above the far wall, needs a model below it', imgs=[('backdrop', 0.5, 1.45, 12.3, 4.3)],
         texts=[T(0.6, 5.95, 12.1, 1.3, ['Gates to the wall are enough: far-half error 0.6 to 0.8 % (5.5 mm of gates: 0.7 to 1.1 %; gates to 0.75 mm only: 6 to 9 %). Near half within 0.1 % in every case',
                                        'To the wall + 0.3 mm a wrong backdrop costs under 1 %; to the wall + 1 mm it costs 7 to 14 % in the third quarter. The 2 % spread at the left is the noise of single MC runs'], 14, bullets=True)],
         notes='Poiseuille, 2 mm channel, three MC runs: nothing below, 17.5 /mm at rest below, 35 /mm at rest below (blood phase function). Left and middle: ratio to the run without backdrop. '
               'Below the wall the backdrop raises the second moment by 1.6 % (35 /mm) or 0.9 % (17.5 /mm) at 2.5 mm and by 24 or 17 % at 5 to 6 mm, and the signal up to 2.6 times. '
               'Right: fits with the width-independent kernel, which assumes blood at rest with 35 /mm below; filled 1 to 1.5 mm, open 1.5 to 2 mm. The moments of the three runs agree within 0.3 to 0.45 % above the wall, '
               'so the 2 % difference of the 17.5 /mm run with gates to the wall is MC noise amplified by the fit, not a backdrop effect. For an experiment: fit the gates to the far wall, and go deeper only with a backdrop model.'),
    dict(title='Result: the same kernel retrieves a 1 mm channel at twice the speed', imgs=[('width', 0.5, 1.5, 12.3, 4.6)],
         texts=[T(0.6, 6.4, 12.1, 0.6, 'Error per quarter of the channel: +0.3 / −0.8 / −3.2 / −4.4 % with curve shapes borrowed from the 2 mm case; +0.5 / +0.5 / +0.2 / +0.5 % after one outer round.', 15, GREY)],
         notes='Whole-curve fit, width given, nothing below the channel. A second outer round changes the profile by 0.4 % rms. Validated against an MC at 2 mm and 1 mm only.'),
    dict(title='Result: polystyrene spheres, the media of the first experiments', imgs=[('ps', 0.5, 1.5, 7.6, 5.4)],
         texts=[T(8.6, 1.8, 4.2, 1.0, '0.35 %', 54, BLUE, bold=True), T(8.6, 2.85, 4.2, 0.8, 'mean deviation at 10 /mm (worst +1.0 %)', 15, GREY),
                T(8.6, 4.1, 4.2, 1.0, '0.95 %', 54, ORANGE, bold=True), T(8.6, 5.15, 4.2, 0.9, 'at 5 /mm: +1.8 % near 0.5 mm, not yet explained', 15, GREY),
                T(8.6, 6.1, 4.2, 0.9, 'Whole curves from 0.9 mm: lag at g = 0.5 within 0.5 % (10 /mm) and 1.7 % (5 /mm). Shallow gates need a rerun with four wavevector directions', 13, GREY)],
         notes='5 um PS spheres (Mie, mean cosine 0.89), Poiseuille, 2 mm channel, 5 mm/s, nothing below; gates 100 to 1950 um. Not an ordinate effect (48 against 32 ordinates: 0.3 %). '
               'A finer wavenumber grid for the deep gates changes the model by at most 0.4 % (0.30 and 0.92 % with it; figure on the standard grid). The numbers are for the Doppler variance. Whole curves (11 Dec): crossing lags within 0.5 % at levels 0.9 to 0.5 at 10 /mm from 0.4 mm and within 1 % at 5 /mm from 1.5 mm; where the lags exceed 0.5 ms the model falls below the MC by up to 0.025 in g (5 /mm shallow gates: 6 to 7 % early at g = 0.5). Cause found 14 Dec: not the solver tolerance (1e-8 changes nothing), but the mean over the direction of the transverse wavevector relative to the flow, for which two directions are too few beyond about 0.5 ms. With four directions at 5 /mm, gates 0.9 to 1.3 mm: lag at g = 0.5 early by 0.5 to 1.6 % (was 1.9 to 4.8 %), largest difference in g at 900 um 0.002 (was 0.021). Not yet redone: the shallow sets; a remainder of 1 to 2 % at 1.1 to 1.3 mm is unexplained (a refined wavenumber grid changes nothing: 0.06 % at most).'),
    dict(title='Sensitivity: the phase function of blood matters most at shallow gates', imgs=[('alpha', 0.5, 1.5, 12.3, 4.6)],
         texts=[T(0.6, 6.4, 12.1, 0.6, 'Same mean cosine 0.96 and 35 /mm. With α = 1.7 the Doppler variance is up to 2.5 times higher at 0.1 to 0.3 mm and the signal 10 times lower. New MC at α = 1.7: model within 0.5 %.', 15, GREY)],
         notes='Figure: model only. Gated MC at alpha = 1.7 (Poiseuille, 10 Dec): Doppler variance of the model within 0.46 % mean absolute (largest -1.5 %) at 100 to 1950 um, crossing lags of the whole curves within 0.5 % at levels 0.9 to 0.3, both on refined wavenumber grids. The signal level of the model drifts by 13 % against the MC from 0.1 to 1.95 mm (3 % for PS), not examined. Only Poiseuille has an MC at this alpha. Numerical caveat found here: with weak backscatter the wavenumber grid of the lateral weight must be refined (up to 5 % error with gate-to-gate jitter otherwise).'),
    dict(title='Fast flow: 40 cm/s in a coronary needs megahertz A-line rates, 10 mm/s needs 50 kHz', imgs=[('requirements', 0.5, 1.5, 7.6, 5.5)],
         texts=[T(8.5, 1.7, 4.4, 5.3, ['g depends on speed and lag through v τ only: what counts is the flow per A-line',
                                      'PS at 10 mm/s: at 50 kHz the first lag has g > 0.9 at every gate, so the Doppler variance can be used',
                                      'Blood at 40 cm/s: 2 MHz for the same. At 0.8 MHz the first lag is at g = 0.5 beyond 1 mm: whole curves only, and the limit for the far wall',
                                      'Cost of the rate: 12 to 16 dB less sensitivity per A-line at equal power',
                                      'In vivo also: pulsatile flow, a beam held still, lumen 2 to 4 mm'], 15, bullets=True)],
         notes='Lags of the gated MC (Poiseuille, 2 mm channel, 5 mm/s; blood with alpha 0.49, PS spheres of 5 um) scaled with the speed: A-line rate at which the first lag falls at g = 0.9 (solid) or 0.5 (dashed), per gate. '
               'Blood at 40 cm/s, taken as the peak speed: 1.0 / 1.6 / 1.9 MHz at 0.5 / 1 / 1.9 mm for g = 0.9, and 0.39 / 0.63 / 0.76 MHz for g = 0.5. PS at 10 mm/s: 47 kHz (10 /mm) and 37 kHz (5 /mm) at 1.9 mm for g = 0.9; 18 and 14 kHz for g = 0.5. '
               'Formal precision (Fisher analysis, blood, 1000 A-lines, independent lags): the far half degrades slowly up to 0.5 um of flow per A-line and collapses between 0.5 and 1 um; 40 cm/s at 0.5 um per A-line is 0.8 MHz. '
               'Sensitivity: shot-noise limit, proportional to the A-line period; 0.8 to 2 MHz against 50 kHz is 12 to 16 dB. 1000 A-lines take 0.5 to 1.3 ms at these rates and 20 ms at 50 kHz, short against the cardiac cycle. '
               'The scaling with v tau holds only while nothing else decorrelates the signal. Not in the model nor in the MC: beam transit along the flow (v / w = 13 per ms at 40 cm/s, single scattering), rotation and pullback of the catheter, '
               'Brownian motion and shear-induced diffusion (relatively larger at slow flow). A wider lumen at the same peak speed has a lower shear rate, so slower decorrelation: expected, not computed.'),
    dict(title='Open questions and next steps',
         cards=[card(0.5, 1.6, 6.0, 5.4, 'Open', ['Phase function of flowing blood: α = 0.49 or 1.7?', '1 to 2 % excess of the model at PS 5 /mm', '1 to 2 % deficit below the far wall',
                                                 'Beam-transit term missing (1 % at 100 µm)', 'Tail of g at long lags: 1 to 3 % at g = 0.1 in blood; for PS traced to too few wavevector directions, shallow gates to be redone', 'Vessel wall as backdrop: OCT attenuation is not its scattering coefficient']),
                card(6.83, 1.6, 6.0, 5.4, 'Next', ['Experiment: 5 µm PS spheres at 5 and 10 /mm, controlled flow near 10 mm/s', 'Fit measured curves with the PS kernels, gates to the far wall',
                                                  'Blood: the model now agrees with the MC at both α (0.5 %); which α holds must come from data', 'Noise and A-line rate: the far wall needs less than 0.5 µm of flow per A-line', 'Then: full blood'])],
         notes='The model chain is validated on simulated data only. The first experiment decides whether the PS kernels describe real measurements.'),
]


# ---------------------------------------------------------------------------------------------- helpers
def imsize(name):
    try:
        from PIL import Image
        with Image.open(f'{HERE}/figs/{name}.png') as im: return im.size
    except ImportError:
        import matplotlib.image as mi
        a = mi.imread(f'{HERE}/figs/{name}.png'); return a.shape[1], a.shape[0]


def fit(name, x, y, w, h):
    """Largest box of the picture's aspect inside (x, y, w, h); centred vertically, left-aligned for equations, centred for figures."""
    pw, ph = imsize(name); r = pw / ph
    if w / h > r: ww, hh = h * r, h
    else: ww, hh = w, w / r
    return (x if name.startswith('eq_') else x + (w - ww) / 2), y + (h - hh) / 2, ww, hh


def preview():
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt, matplotlib.image as mi
    from matplotlib.patches import Rectangle, FancyBboxPatch
    os.makedirs(f'{HERE}/preview', exist_ok=True); plt.rcParams['font.family'] = 'Arial'                      # Arial, as in the deck
    wrap = lambda s, w, size: textwrap.fill(s, max(8, int(w * 72 / (0.47 * size))))
    for n, s in enumerate(S, 1):
        fg = plt.figure(figsize=(SW, SH)); a = fg.add_axes([0, 0, 1, 1]); a.set_xlim(0, SW); a.set_ylim(SH, 0); a.axis('off'); dark = s.get('dark')
        a.add_patch(Rectangle((0, 0), SW, SH, fc='#' + (NAVY if dark else 'FFFFFF'), ec='none'))
        if dark: a.text(0.9, 3.0, wrap(s['title'], 11.5, 40), fontsize=40, fontweight='bold', color='white', va='center')
        else: a.text(0.5, 0.8, wrap(s['title'], 12.3, 26), fontsize=26, fontweight='bold', color='#' + INK, va='center')
        for name, x, y, w, h in s.get('imgs', []):
            x, y, w, h = fit(name, x, y, w, h); a.imshow(mi.imread(f'{HERE}/figs/{name}.png'), extent=(x, x + w, y + h, y), aspect='auto', zorder=2)
        for t in s.get('texts', []):
            a.add_patch(Rectangle((t['x'], t['y']), t['w'], t['h'], fc='none', ec='#dddddd', lw=0.5, ls=':'))
            txt = '\n'.join(('• ' if t['bullets'] else '') + wrap(p, t['w'] - (0.3 if t['bullets'] else 0), t['size']) + ('\n' if t['bullets'] else '') for p in t['paras'])
            a.text(t['x'] + 0.05, t['y'] + 0.05, txt, fontsize=t['size'], color='#' + t['color'], va='top', fontweight='bold' if t['bold'] else 'normal', linespacing=1.15)
        for c in s.get('cards', []):
            a.add_patch(FancyBboxPatch((c['x'], c['y']), c['w'], c['h'], boxstyle='round,pad=0,rounding_size=0.15', fc='#' + PALE, ec='none'))
            a.text(c['x'] + 0.35, c['y'] + 0.55, c['head'], fontsize=24, fontweight='bold', color='#' + BLUE, va='center')
            a.text(c['x'] + 0.35, c['y'] + 1.1, '\n\n'.join('• ' + wrap(p, c['w'] - 1.0, 17) for p in c['items']), fontsize=17, va='top', color='#' + INK, linespacing=1.1)
        a.set_xlim(0, SW); a.set_ylim(SH, 0); fg.savefig(f'{HERE}/preview/slide_{n:02d}.png', dpi=60); plt.close(fg)
    print('preview written')


def arial(path):
    """Theme fonts (headings, body, notes) to Arial: rewrites the latin typefaces of the theme parts in the saved file."""
    import zipfile, re, shutil
    tmp = path + '.tmp'
    with zipfile.ZipFile(path) as zi, zipfile.ZipFile(tmp, 'w', zipfile.ZIP_DEFLATED) as zo:
        for it in zi.infolist():
            d = zi.read(it.filename)
            if it.filename.startswith('ppt/theme/'): d = re.sub(rb'<a:latin typeface="[^"]*"', b'<a:latin typeface="Arial"', d)
            zo.writestr(it, d)
    shutil.move(tmp, path)


def build():
    from pptx import Presentation
    from pptx.util import Inches, Pt
    from pptx.dml.color import RGBColor
    from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
    from pptx.enum.shapes import MSO_SHAPE
    from pptx.opc.package import Part
    from pptx.opc.packuri import PackURI
    from pptx.oxml.ns import qn
    from lxml import etree
    prs = Presentation(); prs.slide_width = Inches(SW); prs.slide_height = Inches(SH); lay = prs.slide_layouts[5]
    tp = lay.placeholders[0]; tp.left, tp.top, tp.width, tp.height = Inches(0.5), Inches(0.3), Inches(12.33), Inches(1.0)
    prs.core_properties.title = S[0]['title']; prs.core_properties.author = 'Gijs van Soest'
    rgb = lambda c: RGBColor.from_string(c); nsvg = [0]

    def picture(sl, name, x, y, w, h):
        x, y, w, h = fit(name, x, y, w, h); pic = sl.shapes.add_picture(f'{HERE}/figs/{name}.png', Inches(x), Inches(y), Inches(w), Inches(h)); pic.name = name
        nsvg[0] += 1; part = Part(PackURI(f'/ppt/media/{name}_{nsvg[0]}.svg'), 'image/svg+xml', prs.part.package, open(f'{HERE}/figs/{name}.svg', 'rb').read())
        rid = sl.part.relate_to(part, 'http://schemas.openxmlformats.org/officeDocument/2006/relationships/image')
        blip = pic._element.xpath('.//a:blip')[0]; ext = etree.SubElement(etree.SubElement(blip, qn('a:extLst')), qn('a:ext')); ext.set('uri', '{96DAC541-7B7A-43D3-8B79-37D633B846F1}')
        sb = etree.SubElement(ext, '{http://schemas.microsoft.com/office/drawing/2016/SVG/main}svgBlip', nsmap={'asvg': 'http://schemas.microsoft.com/office/drawing/2016/SVG/main'})
        sb.set(qn('r:embed'), rid)
        pic._element.xpath('.//p:cNvPr')[0].set('descr', f'{name}: vector graphic (figs/{name}.svg)')

    def para(tf, first, text, size, color, bold=False, bullet=False, space=0, align='l'):
        p = tf.paragraphs[0] if first else tf.add_paragraph(); r = p.add_run(); r.text = text; r.font.size = Pt(size); r.font.bold = bold; r.font.color.rgb = rgb(color); r.font.name = 'Arial'
        p.space_after = Pt(space); p.alignment = {'l': PP_ALIGN.LEFT, 'c': PP_ALIGN.CENTER}[align]
        if bullet:
            pPr = p._p.get_or_add_pPr(); pPr.set('marL', str(int(Inches(0.28)))); pPr.set('indent', str(-int(Inches(0.28))))
            bc = etree.SubElement(pPr, qn('a:buClr')); etree.SubElement(bc, qn('a:srgbClr')).set('val', BLUE)
            etree.SubElement(pPr, qn('a:buFont')).set('typeface', 'Arial'); etree.SubElement(pPr, qn('a:buChar')).set('char', '•')
        return p

    def textbox(sl, t):
        tb = sl.shapes.add_textbox(Inches(t['x']), Inches(t['y']), Inches(t['w']), Inches(t['h'])); tf = tb.text_frame; tf.word_wrap = True
        tf.margin_left = tf.margin_right = Inches(0.05); tf.margin_top = tf.margin_bottom = Inches(0.03)
        for i, p in enumerate(t['paras']): para(tf, i == 0, p, t['size'], t['color'], t['bold'], t['bullets'], 10 if t['bullets'] else 0, t['align'])

    for s in S:
        sl = prs.slides.add_slide(lay); dark = s.get('dark'); ti = sl.shapes.title; tf = ti.text_frame; tf.word_wrap = True; tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        tf.margin_left = tf.margin_right = Inches(0.05)
        if dark:
            sl.background.fill.solid(); sl.background.fill.fore_color.rgb = rgb(NAVY); ti.left, ti.top, ti.width, ti.height = Inches(0.9), Inches(1.6), Inches(11.5), Inches(2.5)
        tf.paragraphs[0].alignment = PP_ALIGN.LEFT; r = tf.paragraphs[0].add_run(); r.text = s['title']; r.font.size = Pt(38 if dark else 26); r.font.bold = True
        r.font.color.rgb = rgb('FFFFFF' if dark else INK); r.font.name = 'Arial'
        for im in s.get('imgs', []): picture(sl, *im)
        for t in s.get('texts', []): textbox(sl, t)
        for c in s.get('cards', []):
            sh = sl.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(c['x']), Inches(c['y']), Inches(c['w']), Inches(c['h'])); sh.adjustments[0] = 0.04
            sh.fill.solid(); sh.fill.fore_color.rgb = rgb(PALE); sh.line.fill.background(); sh.shadow.inherit = False
            tf = sh.text_frame; tf.word_wrap = True; tf.vertical_anchor = MSO_ANCHOR.TOP; tf.margin_left = tf.margin_right = Inches(0.35); tf.margin_top = Inches(0.3)
            para(tf, True, c['head'], 24, BLUE, bold=True, space=12)
            for p in c['items']: para(tf, False, p, 17, INK, bullet=True, space=10)
        if s.get('notes'): sl.notes_slide.notes_text_frame.text = s['notes']
    prs.save(OUT); arial(OUT); print('saved', OUT, len(prs.slides), 'slides')


if __name__ == '__main__':
    preview() if '--preview' in sys.argv else build()
