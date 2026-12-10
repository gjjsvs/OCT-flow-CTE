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
         notes='Overview: problem, four models, approach, results so far, open questions.'),
    dict(title='Aim: the flow profile across an artery, measured from an OCT catheter', imgs=[('f02_geometry', 0.5, 1.5, 12.3, 5.5)],
         notes='The beam crosses the lumen; blood flows across the beam. Inputs from prior imaging: lumen width 0.5 to 3 mm, wall scattering 2 to 15 /mm. '
               'Wanted: v(z) to about 2 mm depth from the decorrelation g(Z, tau) of successive A-lines.'),
    dict(title='Single scattering: the decorrelation rate is the speed over the beam radius',
         imgs=[('eq_g', 0.6, 1.5, 4.9, 1.3), ('eq_single', 6.0, 1.5, 6.8, 1.3), ('f03_single', 0.5, 3.1, 12.3, 3.9)],
         notes='G(Z, tau) = <i(t) i*(t + tau)>, g = G / G(0). One scatterer crossing a Gaussian beam of 1/e^2 radius w: Gaussian decay, 1/tau_c = v / w. '
               'With w = 30 um and 5 mm/s the 1/e lag is 6 ms.'),
    dict(title='In blood the measured rate is 10 to 60 times the single-scattering rate', imgs=[('f04_enhance', 0.5, 1.5, 12.3, 5.5)],
         notes='Gated Monte Carlo, Poiseuille flow, 5 mm/s maximum, 2 mm channel. Rate at 1/e of |g|. Blood: 13 times at 0.1 mm, 34 at 0.5 mm, 43 at 1 mm, 63 at 1.5 mm. '
               'PS spheres at 5 /mm: 5 times at 0.5 mm, 11 at 1 mm. The rate no longer follows the local speed: it saturates with depth.'),
    dict(title='Why: every scattering event in moving blood adds a Doppler shift',
         imgs=[('f05_paths', 0.4, 1.4, 6.2, 5.7), ('eq_paths', 6.7, 1.8, 6.2, 1.3), ('eq_shear', 6.7, 3.5, 6.2, 1.1)],
         texts=[T(6.7, 5.1, 6.1, 1.6, 'Uniform flow cancels along a path (apart from beam transit). The signal is the shear rate v′(z), accumulated over all depths the path visits.', 17)],
         notes='Omega_gamma: Doppler frequency of path gamma; q_e momentum transfer at event e. Summation by parts: in and out directions are along z and the flow is transverse, '
               'so only velocity differences between events remain. A forward event with a deflection of 0.3 rad shifts by about 2 v per um; beam transit is 0.05 v per um.'),
    dict(title='Media: blood and polystyrene spheres differ most in backscatter',
         imgs=[('f06_phasefn', 0.5, 1.45, 12.3, 4.6), ('eq_gk', 0.6, 6.2, 5.6, 0.85)],
         texts=[T(6.8, 6.15, 6.0, 0.95, 'Backscatter 4πp(180°): PS 0.04, blood 0.011 (α = 0.49) or 0.0013 (α = 1.7)', 15, GREY)],
         notes='PS spheres: Mie, n = 1.574 in n = 1.326, 2 % size spread. Blood: Gegenbauer-kernel phase function, g = 0.96, 35 /mm. The exponent alpha of blood is open: '
               '0.49 was used in all runs so far, 1.7 is the alternative.'),
    dict(title='Four models, increasing in physics and in cost', imgs=[('f07_models', 0.5, 1.5, 12.3, 5.5)],
         notes='Single scattering: closed form. EHF: extended Huygens-Fresnel, paraxial, forward multiple scattering with the real phase function. CTE: correlation transfer, '
               'a transport equation for the field correlation, all angles and orders, deterministic. Gated MC: the validation standard, noisy, hours per profile.'),
    dict(title='Gated Monte Carlo: the reference for every model', imgs=[('f08_mc', 0.5, 1.5, 7.4, 5.3)],
         texts=[T(8.4, 1.9, 4.5, 4.6, ['Photon walks with the real phase function', 'Doppler phase per path; coherence gate on path length; confocal detection',
                                      '10⁷ photons, 1.6 GPU-hours per case', 'Gates every 5 µm to 6 mm', 'Noise in the second moment: 0.1 % per 50 µm bin'], 16, bullets=True)],
         notes='Checked against the analytic single-scattering signal (1 %) and the EHF where it holds. Cases: blood with five flow profiles and two backdrops, '
               'PS spheres of 5 um at 5 and 10 /mm.'),
    dict(title='EHF: rate right near the surface, curvature off by 25 % to a factor 2.4',
         imgs=[('eq_ehf', 0.6, 1.45, 9.2, 0.95), ('f09_ehf', 0.5, 2.55, 12.3, 3.9)],
         texts=[T(0.6, 6.55, 12.1, 0.5, 'Paraxial, small angles only. Kept for whole curves at the shallowest gates and for weakly scattering geometries.', 15, GREY)],
         notes='Each layer l is a phase screen moved by v_l tau. Blood, 2 mm channel, 5 mm/s. <Omega^2> of the EHF over the MC: 1.28 at 100 um to 2.4 at 800 um (Poiseuille); '
               '1/e rate 1 % high at 100 um, 36 % at 800 um. The sign of the error depends on the profile, so it cannot be calibrated away.'),
    dict(title='Correlation transfer: a transport equation for the field correlation',
         imgs=[('eq_cte', 0.6, 1.5, 12.1, 1.15), ('f10_cte', 0.5, 3.0, 12.3, 2.5), ('eq_moments', 0.6, 5.85, 7.2, 0.9)],
         texts=[T(8.3, 5.9, 4.5, 0.9, 'Deterministic: no photon chains, no noise', 17, BLUE, bold=True)],
         notes='Radiative transfer with a phase factor per scattering event. Solved per path length (Laplace variable), per transverse wavenumber (beam and confocal weight), '
               'with discrete ordinates in direction and exact eigenmodes in depth. Small lags: moments of the Doppler frequency; finite lags: Krylov space.'),
    dict(title='The second moment is a quadratic form in the shear rate',
         imgs=[('eq_kernel', 0.5, 1.6, 5.9, 1.0), ('f11_kernel', 6.5, 1.45, 6.4, 5.6)],
         texts=[T(0.5, 3.1, 5.7, 3.6, ['Kernel K per gate: one transport solve per medium, core-hours', 'Then any profile and any channel width in milliseconds',
                                      'v′ on 93 cubic B-splines of depth', 'Gates above the far wall see neither the width nor what lies below'], 16, bullets=True)],
         notes='G0 is the gate signal, s the coefficients of the shear rate, H_l the basis. Lines: kernel at the true profile; circles: gated MC. '
               'One kernel of a 3.5 mm blood slab serves every width.'),
    dict(title='Observables: curvature at small lags, lag at 1/e, or the whole curve',
         imgs=[('f13_observables', 0.5, 1.5, 6.8, 5.5), ('eq_curve', 7.6, 1.7, 5.2, 0.9)],
         texts=[T(7.6, 3.0, 5.3, 3.9, ['Second moment: exact kernel; needs lags where 1 − g < 0.1', 'Lag at 1/e: robust, but depends on the shape of the curve',
                                      'Whole curve: needed for fast flow, when few lags fall before g drops', 'A Gaussian shape fails between 0.3 and 1.5 mm, differently per profile'], 16, bullets=True)],
         notes='Fit model for whole curves: g = Phi(y), with <Omega^2> from the kernel and the shape Phi from transfer solves at finite lag at a reference profile; '
               'an outer iteration recomputes the shapes at the estimate.'),
    dict(title='Approach: validate each model against the Monte Carlo, medium by medium',
         imgs=[('f12_profiles', 0.5, 1.6, 5.4, 5.2), ('f12_matrix', 6.2, 1.6, 6.7, 5.2)],
         notes='Profiles: Poiseuille, two skewed, one blunt (all 2 mm, 5 mm/s) and a 1 mm channel at 10 mm/s; backdrops: index-matched or blood at rest below the channel. '
               'Filled: done. PS spheres of 5 um at 5 and 10 /mm are the media of the first experiments, at about 10 mm/s.'),
    dict(title='Result: CTE second moments deviate 0.2 to 0.6 % on average from the MC', imgs=[('f14_forward', 0.5, 1.5, 12.3, 4.7)],
         texts=[T(0.6, 6.45, 12.1, 0.55, 'Eight cases, one kernel. 1 % low at 100 µm (no beam-transit term); up to 1.5 % high at 0.6 to 1.1 mm; 1 to 2 % low below the wall.', 15, GREY)],
         notes='Blood, kernel of the 3.5 mm slab evaluated at the true profiles. Band: plus and minus 1 %. Mean absolute deviation per case 0.23 to 0.62 %.'),
    dict(title='Result: whole curves agree within 1 % in lag down to g = 0.5', imgs=[('f15_curves', 0.5, 1.5, 12.3, 4.8)],
         texts=[T(0.6, 6.5, 12.1, 0.55, 'Lags within 0.7 % at g = 0.9 to 0.5 from 150 µm to 5.9 mm; 1 to 3 % at g = 0.1 at the shallow gates (convergence in the ordinates under test).', 15, GREY)],
         notes='Transfer equation at finite lag, blood, Poiseuille and skewexp. The tail at the shallow gates is being recomputed with 48 instead of 32 ordinates.'),
    dict(title='Result: profiles retrieved from MC data to about 1 % of the maximum speed',
         imgs=[('eq_fit', 0.6, 1.45, 6.4, 1.25), ('f16_inversion', 0.5, 3.0, 12.3, 4.0)],
         texts=[T(7.5, 1.5, 5.3, 1.3, 'Seven MC cases: mean error 0.2 / 0.2 / 0.7 / 1.1 % of the maximum speed per 0.5 mm band, worst −3.2 %', 16)],
         notes='Second moments of the MC per 50 um gate bin against the kernel; spline of the shear rate with knots every 200 um and a smoothness penalty. '
               'Numbers under each panel: median error per 0.5 mm band. The moments leave two branches beyond the velocity maximum; the penalty selects the smooth one.'),
    dict(title='Result: the same kernel retrieves a 1 mm channel at twice the speed', imgs=[('f17_width', 0.5, 1.5, 12.3, 4.6)],
         texts=[T(0.6, 6.4, 12.1, 0.6, 'Error per quarter of the channel: +0.3 / −0.8 / −3.2 / −4.4 % with curve shapes borrowed from the 2 mm case; +0.5 / +0.5 / +0.2 / +0.5 % after one outer round.', 15, GREY)],
         notes='Whole-curve fit, width given. A second outer round changes the profile by 0.4 % rms. Validated against an MC at 2 mm and 1 mm only.'),
    dict(title='Result: polystyrene spheres, the media of the first experiments', imgs=[('f18_ps', 0.5, 1.5, 7.6, 5.4)],
         texts=[T(8.6, 1.8, 4.2, 1.0, '0.35 %', 54, BLUE, bold=True), T(8.6, 2.85, 4.2, 0.8, 'mean deviation at 10 /mm (worst +1.0 %)', 15, GREY),
                T(8.6, 4.1, 4.2, 1.0, '0.95 %', 54, ORANGE, bold=True), T(8.6, 5.15, 4.2, 1.2, 'at 5 /mm: +1.8 % near 0.5 mm, not yet explained', 15, GREY)],
         notes='5 um PS spheres (Mie, g = 0.89), Poiseuille, 2 mm channel, 5 mm/s; gates 100 to 1950 um. Not an ordinate effect (48 against 32 ordinates: 0.3 %). '
               'The deep gates are being recomputed on a finer wavenumber grid.'),
    dict(title='Sensitivity: the phase function of blood matters most at shallow gates', imgs=[('f19_alpha', 0.5, 1.5, 12.3, 4.6)],
         texts=[T(0.6, 6.4, 12.1, 0.6, 'Same g = 0.96 and scattering coefficient 35 /mm. With α = 1.7 the second moment is up to 2.5 times higher at 0.1 to 0.3 mm and the signal 10 times lower. No MC at α = 1.7 yet.', 15, GREY)],
         notes='Model only. Numerical caveat found here: with weak backscatter the wavenumber grid of the lateral weight must be refined (up to 5 % error with gate-to-gate jitter otherwise).'),
    dict(title='Open questions and next steps',
         cards=[card(0.5, 1.6, 6.0, 5.4, 'Open', ['Phase function of flowing blood: α = 0.49 or 1.7?', '1 to 2 % excess of the model at PS 5 /mm', '1 to 2 % deficit below the far wall',
                                                 'Beam-transit term missing (1 % at 100 µm)', 'Tail of g at shallow gates (1 to 3 % at g = 0.1)', 'Wall scattering and lumen width from imaging: error budget']),
                card(6.83, 1.6, 6.0, 5.4, 'Next', ['Experiment: 5 µm PS spheres at 5 and 10 /mm, controlled flow near 10 mm/s', 'Fit measured curves with the PS kernels',
                                                  'MC at α = 1.7 to test the model there', 'Noise and A-line rate: the far wall needs less than 0.5 µm of flow per A-line', 'Then: full blood'])],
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
    os.makedirs(f'{HERE}/preview', exist_ok=True); plt.rcParams['font.family'] = 'Arial'                      # Calibri's small bitmap strikes do not render in matplotlib; Arial is wider, so the check is conservative
    wrap = lambda s, w, size: textwrap.fill(s, max(8, int(w * 72 / (0.47 * size))))
    for n, s in enumerate(S, 1):
        fg = plt.figure(figsize=(SW, SH)); a = fg.add_axes([0, 0, 1, 1]); a.set_xlim(0, SW); a.set_ylim(SH, 0); a.axis('off'); dark = s.get('dark')
        a.add_patch(Rectangle((0, 0), SW, SH, fc='#' + (NAVY if dark else 'FFFFFF'), ec='none'))
        if dark: a.text(0.9, 3.0, wrap(s['title'], 11.5, 40), fontsize=40, fontweight='bold', color='white', va='center')
        else: a.text(0.5, 0.8, wrap(s['title'], 12.3, 28), fontsize=28, fontweight='bold', color='#' + INK, va='center')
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
        p = tf.paragraphs[0] if first else tf.add_paragraph(); r = p.add_run(); r.text = text; r.font.size = Pt(size); r.font.bold = bold; r.font.color.rgb = rgb(color); r.font.name = 'Calibri'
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
        tf.paragraphs[0].alignment = PP_ALIGN.LEFT; r = tf.paragraphs[0].add_run(); r.text = s['title']; r.font.size = Pt(40 if dark else 28); r.font.bold = True
        r.font.color.rgb = rgb('FFFFFF' if dark else INK); r.font.name = 'Calibri'
        for im in s.get('imgs', []): picture(sl, *im)
        for t in s.get('texts', []): textbox(sl, t)
        for c in s.get('cards', []):
            sh = sl.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(c['x']), Inches(c['y']), Inches(c['w']), Inches(c['h'])); sh.adjustments[0] = 0.04
            sh.fill.solid(); sh.fill.fore_color.rgb = rgb(PALE); sh.line.fill.background(); sh.shadow.inherit = False
            tf = sh.text_frame; tf.word_wrap = True; tf.vertical_anchor = MSO_ANCHOR.TOP; tf.margin_left = tf.margin_right = Inches(0.35); tf.margin_top = Inches(0.3)
            para(tf, True, c['head'], 24, BLUE, bold=True, space=12)
            for p in c['items']: para(tf, False, p, 17, INK, bullet=True, space=10)
        if s.get('notes'): sl.notes_slide.notes_text_frame.text = s['notes']
    prs.save(OUT); print('saved', OUT, len(prs.slides), 'slides')


if __name__ == '__main__':
    preview() if '--preview' in sys.argv else build()
