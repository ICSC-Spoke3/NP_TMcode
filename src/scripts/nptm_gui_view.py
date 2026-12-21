#   Copyright (C) 2025   INAF - Osservatorio Astronomico di Cagliari
#
#   This program is free software: you can redistribute it and/or modify
#   it under the terms of the GNU General Public License as published by
#   the Free Software Foundation, either version 3 of the License, or
#   (at your option) any later version.
#
#   This program is distributed in the hope that it will be useful,
#   but WITHOUT ANY WARRANTY; without even the implied warranty of
#   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#   GNU General Public License for more details.
#
#   A copy of the GNU General Public License is distributed along with
#   this program in the COPYING file. If not, see: <https://www.gnu.org/licenses/>.

## @package nptm_gui_view
#  \ingroup python_tools
#  \brief Model view and requirements of the model builder GUI.
#
#  The module turns a built model (the scatterer and geometry configurations
#  of `nptm_model.build_model()`) into a scene of coloured spheres and into
#  the rows of the requirements table, and draws the scene with `pyvista`
#  (in the GUI through `pyvistaqt`) or, without it, with `matplotlib`. It
#  needs `numpy`; the drawing libraries are imported only when they are used,
#  so that the scene and the requirements can be tested without a display.

import math
import os
import threading

import nptm_model
import nptm_estimates as est
import nptm_gui_config as gc
from nptm_model import ModelError

## \brief Lock held while a model is built.
#
#  The random generators use the global sequence of the `random` module,
#  seeded by each build: two builds at the same time would mix their
#  sequences.
BUILD_LOCK = threading.Lock()

## \brief Colours of the sphere types (by type number, cycling).
TYPE_COLOURS = (
    "#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd",
    "#8c564b", "#e377c2", "#17becf", "#bcbd22", "#7f7f7f"
)

## \brief Opacity of the external coating of an inclusion.
HOST_OPACITY = 0.2

## \brief Above this number of spheres, matplotlib draws points instead of surfaces.
MAX_MATPLOTLIB_SURFACES = 400

## \brief Colour of a sphere type.
#
#  \param type_id: `int` Number of the type in the configuration (1 for the first).
#  \return colour: `str` The colour, as `#rrggbb`.
def type_colour(type_id):
    return TYPE_COLOURS[(int(type_id) - 1) % len(TYPE_COLOURS)]

## \brief Scene of a built model: the spheres and their types.
#
#  The types are numbered as in the configuration (`sph_types`), also when
#  the scatterer file leaves out the unused ones. For an inclusion, the
#  first sphere (type 1) is drawn as the other spheres, with the radius of
#  its own outer layer, and the external coating of the aggregate (the
#  extra layer of type 1) is one more entry, marked `host`, centred in the
#  origin as `np_inclusion` models it.
#
#  \param sconf: `dict` The scatterer configuration.
#  \param gconf: `dict` The geometry configuration.
#  \param limits: `dict` The limits of the random generators, as returned
#  by `generator_limits()` (optional: none).
#  \return scene: `dict` `spheres` (list of dict: `x`, `y`, `z`, `r` in
#  meters, `type`, `colour`, `host`; the spheres in their order, then the
#  coating of an inclusion), `types` (list of dict: `type`, `colour`,
#  `radius`, `layers`, `count`), `extent` (largest distance of a sphere
#  surface from the origin, in meters), `max_rad` and `bbox` (the limits,
#  or None) and `application`.
def scene(sconf, gconf, limits=None):
    nsph = int(sconf['nsph'])
    type_ids = sconf.get('type_ids', list(range(1, int(sconf['configurations']) + 1)))
    inclusion = (sconf['application'] == "INCLUSION")
    spheres = []
    counts = {}
    extent = 0.0
    for i in range(nsph):
        t = int(sconf['vec_types'][i]) - 1
        r = float(sconf['ros'][t])
        if inclusion and i == 0:
            # The first sphere of an inclusion: the radius fraction of its
            # own outer layer (the next one is the coating).
            r *= float(sconf['rcf'][t][int(sconf['nshl'][t]) - 1])
        x = float(gconf['vec_sph_x'][i]) if 'vec_sph_x' in gconf else 0.0
        y = float(gconf['vec_sph_y'][i]) if 'vec_sph_y' in gconf else 0.0
        z = float(gconf['vec_sph_z'][i]) if 'vec_sph_z' in gconf else 0.0
        type_id = int(type_ids[t])
        spheres.append({
            'x': x, 'y': y, 'z': z, 'r': r, 'type': type_id,
            'colour': type_colour(type_id), 'host': False
        })
        counts[type_id] = counts.get(type_id, 0) + 1
        extent = max(extent, math.sqrt(x * x + y * y + z * z) + r)
    if inclusion and nsph > 0:
        # The external coating: the radius fraction after those of the
        # layers of type 1, around the origin, as in
        # nptm_model.model_radius().
        t = int(sconf['vec_types'][0]) - 1
        r = float(sconf['ros'][t]) * float(sconf['rcf'][t][int(sconf['nshl'][t])])
        type_id = int(type_ids[t])
        spheres.append({
            'x': 0.0, 'y': 0.0, 'z': 0.0, 'r': r, 'type': type_id,
            'colour': type_colour(type_id), 'host': True
        })
        extent = max(extent, r)
    types = []
    for t in range(int(sconf['configurations'])):
        type_id = int(type_ids[t])
        types.append({
            'type': type_id, 'colour': type_colour(type_id), 'radius': float(sconf['ros'][t]),
            'layers': int(sconf['nshl'][t]), 'count': counts.get(type_id, 0)
        })
    limits = limits or {}
    return {
        'spheres': spheres, 'types': types, 'extent': extent, 'application': sconf['application'],
        'max_rad': limits.get('max_rad', None), 'bbox': limits.get('bbox', None)
    }

## \brief Limits of the random generators of a configuration.
#
#  The maximum radius and the bounding box limit the random particles of
#  both generators.
#
#  \param model: `dict` The model configuration.
#  \return limits: `dict` `max_rad` (meters, or None for a particle with
#  explicit positions) and `bbox` (sizes along x, y, z in meters, or None).
def generator_limits(model):
    limits = {'max_rad': None, 'bbox': None}
    if not gc.is_random(model):
        return limits
    try:
        max_rad = float(gc.get_setting(model, 'particle_settings', 'max_rad', 0.0))
        box = [float(v) for v in gc.get_setting(model, 'particle_settings', 'bound_box', []) or []]
    except (TypeError, ValueError):
        return limits
    if max_rad > 0.0:
        limits['max_rad'] = max_rad
    if len(box) == 3 and min(box) > 0.0:
        limits['bbox'] = box
    return limits

## \brief Half size of the cube that frames a scene and the limits shown.
#
#  \param scn: `dict` The scene, as returned by `scene()`.
#  \param options: `dict` Drawing options (see `DEFAULT_OPTIONS`).
#  \return extent: `float` The half size, in meters.
def frame_extent(scn, options):
    extent = scn['extent']
    if options['max_radius'] and scn.get('max_rad'):
        extent = max(extent, scn['max_rad'])
    if options['bounding_box'] and scn.get('bbox'):
        extent = max(extent, max(scn['bbox']) / 2.0)
    return extent

## \brief Edges of a bounding box centred on the origin.
#
#  \param bbox: `list(float)` Sizes along x, y and z.
#  \param scale: `float` Factor of the coordinates (to draw in micrometers).
#  \return edges: `list(tuple(tuple, tuple))` The twelve edges (start and end points).
def box_edges(bbox, scale):
    hx, hy, hz = (v * scale / 2.0 for v in bbox)
    corners = [(sx * hx, sy * hy, sz * hz) for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)]
    edges = []
    for i in range(8):
        for j in range(i + 1, 8):
            # Corners that differ in one coordinate only.
            if sum(1 for a, b in zip(corners[i], corners[j]) if a != b) == 1:
                edges.append((corners[i], corners[j]))
    return edges

## \brief Size in GiB, as text.
#
#  \param size: `float` Size in bytes.
#  \return text: `str` The size.
def gib_text(size):
    return "{0:.3g} GiB".format(size / est.GIB)

## \brief Rows of the requirements table of a built model.
#
#  The same quantities as the messages of `nptm_model.report_summary()` and
#  `nptm_model.report_resources()`.
#
#  \param sconf: `dict` The scatterer configuration.
#  \param gconf: `dict` The geometry configuration.
#  \param estimates: `dict` The result of `nptm_model.estimate_resources()`.
#  \param overlaps: `dict` The result of `nptm_model.find_overlaps()`
#  (optional).
#  \param protrusions: `dict` The result of `nptm_model.find_protrusions()`
#  (optional).
#  \return rows: `list(tuple(str, str, str))` Label, value and level (`INFO`,
#  `WARNING` or `ERROR`) of each row.
def summary_rows(sconf, gconf, estimates, overlaps=None, protrusions=None):
    summary = nptm_model.model_summary(sconf, gconf)
    rows = [
        ("Spheres", str(sconf['nsph']), "INFO"),
        ("Sphere types used", str(sconf['configurations']), "INFO"),
        ("Scales", str(sconf['nxi']), "INFO"),
    ]
    if summary['rmin'] == summary['rmax']:
        rows.append(("Sphere radius", "%.4e m"%summary['rmin'], "INFO"))
    else:
        rows.append(("Smallest sphere radius", "%.4e m"%summary['rmin'], "INFO"))
        rows.append(("Largest sphere radius", "%.4e m"%summary['rmax'], "INFO"))
    rows.append(("Equivalent volume radius", "%.4e m"%summary['reqv'], "INFO"))
    rows.append(("Encircling radius (origin)", "%.4e m"%summary['rcirc'], "INFO"))
    if overlaps is not None and sconf['application'] != "SPHERE":
        count = len(overlaps['pairs'])
        rows.append(("Overlapping pairs (tolerance %.2e m)"%overlaps['tolerance'], str(count) if count else "none",
                     "ERROR" if count else "INFO"))
    if protrusions is not None and sconf['application'] == "INCLUSION":
        count = len(protrusions['spheres'])
        rows.append(("External coating radius", "%.4e m"%protrusions['radius'], "INFO"))
        rows.append(("Spheres outside the coating", str(count) if count else "none", "ERROR" if count else "INFO"))
    if estimates['matrix'] > 0:
        rows.append(("Cluster matrix", gib_text(estimates['matrix']), "INFO"))
    rows.append(("Host memory per thread", gib_text(estimates['per_thread']), "INFO"))
    rows.append(("Output data", gib_text(estimates['output']), "INFO"))
    if estimates['max_host_ram'] > 0.0:
        threads = estimates['host_threads']
        rows.append(("Threads in the host memory", str(threads) if threads > 0 else "none",
                     "INFO" if threads > 0 else "WARNING"))
    if estimates['gpu_per_thread'] > 0:
        rows.append(("GPU memory per thread (MAGMA)", gib_text(estimates['gpu_per_thread']), "INFO"))
        if estimates['max_gpu_ram'] > 0.0:
            threads = estimates['gpu_threads']
            rows.append(("Threads on each GPU", str(threads) if threads > 0 else "none",
                         "INFO" if threads > 0 else "WARNING"))
    rows.append(("Detected CPUs", str(estimates['cpu_count']), "INFO"))
    return rows

## \brief Build a model for the view, without changing the current folder.
#
#  The function can run in a worker thread: it builds a copy of the
#  configuration with absolute paths (see `nptm_gui_config.absolute_paths()`)
#  and collects the messages instead of reporting them.
#
#  \param model: `dict` The model configuration (not modified).
#  \param base: `str` Folder that the paths of the configuration are relative to.
#  \return result: `dict` `sconf`, `gconf`, `estimates`, `scene`, `rows`,
#  `overlaps` (of `nptm_model.find_overlaps()`), `protrusions` (of
#  `nptm_model.find_protrusions()`) and `generated` (of
#  `nptm_gui_config.generated_spheres()`), None if the model could not be
#  built; `messages` (list of (level, text)) and `error` (the message of
#  the failure, or None).
def build_view(model, base):
    messages = []
    result = {
        'sconf': None, 'gconf': None, 'estimates': None, 'scene': None, 'rows': None,
        'overlaps': None, 'protrusions': None, 'generated': None, 'messages': messages, 'error': None
    }
    problems = gc.check_config(model)
    if problems:
        result['error'] = problems[0]
        return result
    config = gc.build_config(gc.absolute_paths(model, base))
    try:
        with BUILD_LOCK:
            sconf, gconf = nptm_model.build_model(config, log=lambda level, text: messages.append((level, text)))
        estimates = nptm_model.estimate_resources(config, gconf, sconf)
    except ModelError as ex:
        result['error'] = str(ex)
        return result
    except Exception as ex:
        result['error'] = "internal error of the model builder: %s"%repr(ex)
        return result
    overlaps = nptm_model.find_overlaps(sconf, gconf)
    protrusions = nptm_model.find_protrusions(sconf, gconf)
    result.update({
        'sconf': sconf, 'gconf': gconf, 'estimates': estimates,
        'scene': scene(sconf, gconf, generator_limits(model)),
        'rows': summary_rows(sconf, gconf, estimates, overlaps, protrusions),
        'overlaps': overlaps, 'protrusions': protrusions, 'generated': gc.generated_spheres(sconf, gconf)
    })
    return result

## \brief Libraries that can draw the model in the GUI, in order of preference.
BACKENDS = ("pyvista", "matplotlib")

## \brief Libraries installed to draw the model.
#
#  \return backends: `list(str)` `pyvista` (with `pyvistaqt`) and
#  `matplotlib`, for those that can be imported.
def available_backends():
    result = []
    try:
        import pyvistaqt
        import pyvista
        result.append("pyvista")
    except ImportError:
        pass
    try:
        import matplotlib
        result.append("matplotlib")
    except ImportError:
        pass
    return result

## \brief Box size above which `compact_size()` estimates the lattice instead of building it.
COMPACT_EXACT_LIMIT = 200000

## \brief Number of lattice spheres that the COMPACT generator would erode.
#
#  The work of the COMPACT generator grows with the square of this number
#  (each removal looks at all the spheres left); the GUI asks before large
#  lattices.
#
#  \param model: `dict` The model configuration.
#  \return count: `int` The number of lattice spheres (estimated above
#  `COMPACT_EXACT_LIMIT` cells of the box), or 0 if the model is not a
#  random particle of the COMPACT generator (or its radii are not valid).
def compact_size(model):
    if not gc.is_random(model):
        return 0
    if str(gc.get_setting(model, 'system_settings', 'rnd_engine', "LOOSE")) != "COMPACT":
        return 0
    try:
        radii = [float(r) for r in gc.get_setting(model, 'particle_settings', 'radii', []) or []]
        max_rad = float(gc.get_setting(model, 'particle_settings', 'max_rad', 0.0))
    except (TypeError, ValueError):
        return 0
    if not radii or min(radii) <= 0.0 or max_rad <= radii[0]:
        return 0
    bbox = generator_limits(model)['bbox']
    x_size, y_size, z_size = nptm_model.compact_box(max_rad, radii[0])
    box = x_size * y_size * z_size
    if box > COMPACT_EXACT_LIMIT:
        # The sphere fills about pi / 6 of the box: an estimate, without
        # building a very large lattice.
        return int(box * math.pi / 6.0)
    return len(nptm_model.compact_lattice(max_rad, radii[0], bbox))

## \brief Library that the GUI uses to draw the model.
#
#  \param preferred: `str` The library chosen by the user (optional).
#  \return backend: `str` The preferred library if it is installed, else
#  the first installed one of `BACKENDS`, or None if none is.
def view_backend(preferred=None):
    available = available_backends()
    if preferred in available:
        return preferred
    return available[0] if available else None

## \brief Points of the surface of a sphere, as matplotlib draws them.
#
#  \param sphere: `dict` A sphere of `scene()`.
#  \param scale: `float` Factor of the coordinates (to draw in micrometers).
#  \param steps: `int` Number of steps in latitude (twice as many in longitude).
#  \return x, y, z: `tuple(numpy.ndarray)` The coordinates of the surface.
def sphere_surface(sphere, scale, steps):
    import numpy as np
    u = np.linspace(0.0, 2.0 * np.pi, 2 * steps + 1)
    v = np.linspace(0.0, np.pi, steps + 1)
    r = sphere['r'] * scale
    x = sphere['x'] * scale + r * np.outer(np.cos(u), np.sin(v))
    y = sphere['y'] * scale + r * np.outer(np.sin(u), np.sin(v))
    z = sphere['z'] * scale + r * np.outer(np.ones_like(u), np.cos(v))
    return (x, y, z)

## \brief Colour of the axes through the origin (distinct from the type colours).
ORIGIN_COLOUR = "#202020"

## \brief Length of the axes through the origin, as a fraction of the extent of the scene.
ORIGIN_LENGTH = 1.25

## \brief Opacity of the spheres when the view shows through them.
SEE_THROUGH_OPACITY = 0.3

## \brief Default drawing options of `draw_matplotlib()` and `draw_pyvista()`.
#
#  `origin`: draw the x, y and z axes through the origin of the coordinates;
#  `see_through`: draw the spheres translucent; `max_radius`: draw the
#  maximum radius of a random particle as a transparent sphere;
#  `bounding_box`: draw the edges of the bounding box of the random
#  generators; `background`: colour of the background, as `#rrggbb` (None
#  for the default of the library).
DEFAULT_OPTIONS = {
    'origin': True, 'see_through': False, 'max_radius': True, 'bounding_box': True, 'background': None
}

## \brief Background colours offered by the GUI: (label, colour); None is the default of the library.
BACKGROUNDS = (
    ("Default", None), ("White", "#ffffff"), ("Light grey", "#d9d9d9"),
    ("Dark grey", "#404040"), ("Black", "#000000")
)

## \brief Colour of the axes through the origin and of the labels on a dark background.
ORIGIN_COLOUR_ON_DARK = "#e6e6e6"

## \brief Background of matplotlib drawings when none is chosen.
MATPLOTLIB_BACKGROUND = "#ffffff"

## \brief Whether a text is a colour as `#rrggbb`.
#
#  \param colour: `str` The text.
#  \return valid: `bool` True for a colour as `#rrggbb`.
def is_colour(colour):
    if not isinstance(colour, str) or len(colour) != 7 or colour[0] != "#":
        return False
    try:
        int(colour[1:], 16)
    except ValueError:
        return False
    return True

## \brief Whether a colour is dark (relative luminance below 0.4).
#
#  \param colour: `str` The colour, as `#rrggbb`.
#  \return dark: `bool` True for a dark colour.
def is_dark(colour):
    if not is_colour(colour):
        return False
    channels = []
    for i in (1, 3, 5):
        c = int(colour[i:i + 2], 16) / 255.0
        # sRGB to linear light (WCAG relative luminance).
        channels.append(c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4)
    luminance = 0.2126 * channels[0] + 0.7152 * channels[1] + 0.0722 * channels[2]
    return luminance < 0.4

## \brief Colour of the axes through the origin and of the labels on a background.
#
#  \param background: `str` The background, as `#rrggbb` (None: a light one).
#  \return colour: `str` `ORIGIN_COLOUR` on a light background,
#  `ORIGIN_COLOUR_ON_DARK` on a dark one.
def foreground_colour(background):
    return ORIGIN_COLOUR_ON_DARK if is_dark(background) else ORIGIN_COLOUR

## \brief Directions of the view buttons: camera position (from the origin), view up, elevation and azimuth.
#
#  `x`, `y` and `z` look at the origin from the positive side of the axis,
#  with z upwards (y upwards for the z axis), so that the other two axes
#  are seen as in a right-handed frame; None is the default orientation
#  (pyvista: isometric; matplotlib: elevation 30 and azimuth -60 degrees).
VIEW_DIRECTIONS = {
    None: {'position': None, 'up': None, 'elev': 30.0, 'azim': -60.0},
    'x': {'position': (1.0, 0.0, 0.0), 'up': (0.0, 0.0, 1.0), 'elev': 0.0, 'azim': 0.0},
    'y': {'position': (0.0, 1.0, 0.0), 'up': (0.0, 0.0, 1.0), 'elev': 0.0, 'azim': 90.0},
    'z': {'position': (0.0, 0.0, 1.0), 'up': (0.0, 1.0, 0.0), 'elev': 90.0, 'azim': -90.0},
}

## \brief Colour of the maximum radius and of the bounding box.
LIMIT_COLOUR = "#a0a0a0"

## \brief Opacity of the sphere of the maximum radius.
LIMIT_OPACITY = 0.08

## \brief The axes through the origin of a scene.
#
#  Each axis goes from -L to +L, with L = `ORIGIN_LENGTH` times the extent
#  of the scene, so that it comes out of the particle on both sides and its
#  crossing marks the origin.
#
#  \param scn: `dict` The scene, as returned by `scene()`.
#  \param scale: `float` Factor of the coordinates (to draw in micrometers).
#  \return axes: `list(tuple(str, tuple, tuple))` Label, start and end point.
def origin_axes(scn, scale):
    length = ORIGIN_LENGTH * max(scn['extent'] * scale, 1.0e-12)
    return [
        ("x", (-length, 0.0, 0.0), (length, 0.0, 0.0)),
        ("y", (0.0, -length, 0.0), (0.0, length, 0.0)),
        ("z", (0.0, 0.0, -length), (0.0, 0.0, length)),
    ]

## \brief Drawing options completed with the defaults.
#
#  \param options: `dict` Options (None for the defaults).
#  \return options: `dict` The completed options.
def drawing_options(options):
    result = dict(DEFAULT_OPTIONS)
    result.update(options or {})
    return result

## \brief Draw a scene on 3D matplotlib axes.
#
#  Lengths are drawn in micrometers. Above `MAX_MATPLOTLIB_SURFACES`
#  spheres, the spheres are drawn as points. The axes through the origin
#  are drawn over the spheres, so that the origin stays visible.
#
#  \param axes: `mpl_toolkits.mplot3d.Axes3D` The axes (cleared first).
#  \param scn: `dict` The scene, as returned by `scene()`.
#  \param options: `dict` Drawing options (see `DEFAULT_OPTIONS`).
#  \param keep_view: `bool` Whether to keep the orientation and the limits
#  of the view (false: the default orientation, limits fitted to the scene).
def draw_matplotlib(axes, scn, options=None, keep_view=False):
    options = drawing_options(options)
    foreground = foreground_colour(options['background'] or MATPLOTLIB_BACKGROUND)
    view = (axes.elev, axes.azim, getattr(axes, 'roll', 0.0))
    limits = (axes.get_xlim(), axes.get_ylim(), axes.get_zlim())
    axes.clear()
    background_matplotlib(axes, options['background'])
    # Draw in the order of the calls: the origin axes come last, on top.
    axes.computed_zorder = False
    scale = 1.0e6
    alpha = SEE_THROUGH_OPACITY if options['see_through'] else 1.0
    spheres = scn['spheres']
    if options['max_radius'] and scn.get('max_rad'):
        # First, so that the particle is drawn over it.
        limit = {'x': 0.0, 'y': 0.0, 'z': 0.0, 'r': scn['max_rad']}
        x, y, z = sphere_surface(limit, scale, 24)
        axes.plot_surface(x, y, z, color=LIMIT_COLOUR, linewidth=0, shade=False, alpha=LIMIT_OPACITY)
    if len(spheres) > MAX_MATPLOTLIB_SURFACES:
        for sphere_type in scn['types']:
            chosen = [s for s in spheres if s['type'] == sphere_type['type'] and not s['host']]
            if chosen:
                axes.scatter([s['x'] * scale for s in chosen], [s['y'] * scale for s in chosen],
                             [s['z'] * scale for s in chosen], color=sphere_type['colour'], s=8, alpha=alpha)
    else:
        steps = 12 if len(spheres) <= 50 else 6
        for sphere in spheres:
            if sphere['host']:
                continue
            x, y, z = sphere_surface(sphere, scale, steps)
            axes.plot_surface(x, y, z, color=sphere['colour'], linewidth=0, shade=True, alpha=alpha)
    for sphere in spheres:
        if sphere['host']:
            x, y, z = sphere_surface(sphere, scale, 24)
            axes.plot_wireframe(x, y, z, color=sphere['colour'], linewidth=0.4, alpha=0.5)
    if options['bounding_box'] and scn.get('bbox'):
        for start, end in box_edges(scn['bbox'], scale):
            axes.plot([start[0], end[0]], [start[1], end[1]], [start[2], end[2]],
                      color=LIMIT_COLOUR, linewidth=1.0, linestyle="--", zorder=9)
    extent = max(frame_extent(scn, options) * scale, 1.0e-12)
    if options['origin']:
        for label, start, end in origin_axes(scn, scale):
            axes.plot([start[0], end[0]], [start[1], end[1]], [start[2], end[2]],
                      color=foreground, linewidth=1.2, zorder=10)
            axes.text(end[0], end[1], end[2], label, color=foreground, zorder=11)
        axes.scatter([0.0], [0.0], [0.0], color=foreground, s=25, zorder=12)
    # The same limits with and without the origin axes, so that the
    # switches do not change the zoom; with keep_view, the limits of the
    # previous drawing (the zoom of the user), also when the particle grows.
    extent *= ORIGIN_LENGTH
    for index, axis in enumerate(('x', 'y', 'z')):
        if keep_view:
            getattr(axes, 'set_%slim'%axis)(*limits[index])
        else:
            getattr(axes, 'set_%slim'%axis)(-extent, extent)
        getattr(axes, 'set_%slabel'%axis)(axis + " (um)")
    axes.set_box_aspect((1, 1, 1))
    if keep_view:
        axes.view_init(elev=view[0], azim=view[1], roll=view[2])

## \brief Set the background of matplotlib 3D axes and of their figure.
#
#  With a chosen colour, the panes of the axes take it too (transparent),
#  so that the background is uniform; the labels and ticks take the colour
#  of `foreground_colour()`. Without one, the defaults of matplotlib.
#
#  \param axes: `mpl_toolkits.mplot3d.Axes3D` The axes.
#  \param background: `str` The colour, as `#rrggbb` (None for the default).
def background_matplotlib(axes, background):
    colour = background if is_colour(background) else MATPLOTLIB_BACKGROUND
    foreground = foreground_colour(colour)
    axes.figure.set_facecolor(colour)
    axes.set_facecolor(colour)
    for axis in (axes.xaxis, axes.yaxis, axes.zaxis):
        if is_colour(background):
            axis.set_pane_color((0.0, 0.0, 0.0, 0.0))
        else:
            # The default panes of matplotlib 3D axes.
            axis.set_pane_color((0.95, 0.95, 0.95, 0.5))
        axis.label.set_color(foreground)
        axis.set_tick_params(colors=foreground)

## \brief Turn matplotlib 3D axes towards a direction of `VIEW_DIRECTIONS`.
#
#  \param axes: `mpl_toolkits.mplot3d.Axes3D` The axes.
#  \param direction: `str` `x`, `y`, `z`, or None for the default orientation.
def orient_matplotlib(axes, direction):
    view = VIEW_DIRECTIONS[direction]
    axes.view_init(elev=view['elev'], azim=view['azim'], roll=0.0)

## \brief Remove the meshes and labels of a pyvista plotter.
#
#  The camera and the orientation widget of the axes stay.
#
#  \param plotter: `pyvista.Plotter` The plotter.
def clear_pyvista(plotter):
    if hasattr(plotter, 'clear_actors'):
        plotter.clear_actors()
    else:
        for name in list(plotter.renderer.actors):
            plotter.remove_actor(name, render=False)

## \brief Draw a scene with a pyvista plotter.
#
#  The spheres of each type are merged in one mesh; the external coating
#  of an inclusion is translucent. The axes through the origin come out of the
#  particle on both sides (inside, the spheres hide them, unless they are
#  drawn see-through).
#
#  \param plotter: `pyvista.Plotter` The plotter (for instance a
#  `pyvistaqt.QtInteractor`), cleared first.
#  The orientation widget of the axes is added by the caller, once: the
#  function keeps the camera when asked, so that the widget follows it.
#
#  \param scn: `dict` The scene, as returned by `scene()`.
#  \param options: `dict` Drawing options (see `DEFAULT_OPTIONS`).
#  \param keep_view: `bool` Whether to keep the camera (position, focus,
#  orientation and zoom); false resets it on the scene.
def draw_pyvista(plotter, scn, options=None, keep_view=False):
    import pyvista as pv
    options = drawing_options(options)
    camera = plotter.camera_position if keep_view else None
    clear_pyvista(plotter)
    background = background_pyvista(plotter, options['background'])
    foreground = foreground_colour(background)
    scale = 1.0e6
    opacity = SEE_THROUGH_OPACITY if options['see_through'] else 1.0
    spheres = scn['spheres']
    resolution = 24 if len(spheres) <= 100 else (12 if len(spheres) <= 1000 else 8)
    for sphere_type in scn['types']:
        meshes = [
            pv.Sphere(radius=s['r'] * scale, center=(s['x'] * scale, s['y'] * scale, s['z'] * scale),
                      theta_resolution=resolution, phi_resolution=resolution)
            for s in spheres if s['type'] == sphere_type['type'] and not s['host']
        ]
        if meshes:
            mesh = meshes[0] if len(meshes) == 1 else meshes[0].merge(meshes[1:])
            plotter.add_mesh(mesh, color=sphere_type['colour'], smooth_shading=True, opacity=opacity)
    for sphere in spheres:
        if sphere['host']:
            mesh = pv.Sphere(radius=sphere['r'] * scale, center=(sphere['x'] * scale, sphere['y'] * scale,
                             sphere['z'] * scale), theta_resolution=48, phi_resolution=48)
            plotter.add_mesh(mesh, color=sphere['colour'], opacity=HOST_OPACITY, smooth_shading=True)
    if options['max_radius'] and scn.get('max_rad'):
        plotter.add_mesh(pv.Sphere(radius=scn['max_rad'] * scale, center=(0.0, 0.0, 0.0),
                                   theta_resolution=48, phi_resolution=48),
                         color=LIMIT_COLOUR, opacity=LIMIT_OPACITY, smooth_shading=True)
    if options['bounding_box'] and scn.get('bbox'):
        hx, hy, hz = (v * scale / 2.0 for v in scn['bbox'])
        plotter.add_mesh(pv.Box(bounds=(-hx, hx, -hy, hy, -hz, hz)), color=LIMIT_COLOUR,
                         style='wireframe', line_width=1.5)
    if options['origin']:
        extent = max(scn['extent'] * scale, 1.0e-12)
        for label, start, end in origin_axes(scn, scale):
            plotter.add_mesh(pv.Line(start, end), color=foreground, line_width=2)
            plotter.add_point_labels([end], [label], text_color=foreground, point_size=1,
                                     shape_opacity=0.0, show_points=False)
        plotter.add_mesh(pv.Sphere(radius=0.02 * extent, center=(0.0, 0.0, 0.0)), color=foreground)
    if camera is not None:
        plotter.camera_position = camera
        # Keep the camera, but show the spheres that grow out of the
        # previous depth range.
        plotter.reset_camera_clipping_range()
    else:
        plotter.reset_camera()
    plotter.render()

## \brief Default background of pyvista plotters, as `#rrggbb`.
#
#  \return colour: `str` The background of the global theme of pyvista, or
#  None if it cannot be read.
def pyvista_default_background():
    try:
        import pyvista as pv
        rgb = pv.global_theme.background.int_rgb
        return "#%02x%02x%02x"%tuple(int(c) for c in rgb[:3])
    except Exception:
        return None

## \brief Set the background of a pyvista plotter.
#
#  \param plotter: `pyvista.Plotter` The plotter.
#  \param background: `str` The colour, as `#rrggbb` (None for the default of pyvista).
#  \return colour: `str` The background set, as `#rrggbb` (None if unknown).
def background_pyvista(plotter, background):
    colour = background if is_colour(background) else pyvista_default_background()
    if colour is not None:
        plotter.set_background(colour)
    return colour

## \brief Turn the camera of a pyvista plotter towards a direction of `VIEW_DIRECTIONS`.
#
#  The camera frames the whole scene.
#
#  \param plotter: `pyvista.Plotter` The plotter.
#  \param direction: `str` `x`, `y`, `z`, or None for the isometric view.
def orient_pyvista(plotter, direction):
    view = VIEW_DIRECTIONS[direction]
    if view['position'] is None:
        plotter.view_isometric()
    else:
        plotter.view_vector(view['position'], viewup=view['up'])
    plotter.render()

## \brief Image formats of `export_view()`: (description, extension) by library.
EXPORT_FORMATS = {
    'pyvista': (("PNG image", "png"), ("JPEG image", "jpg"), ("TIFF image", "tif")),
    'matplotlib': (("PNG image", "png"), ("PDF document", "pdf"), ("SVG drawing", "svg")),
}

## \brief Resolution of the images of the matplotlib view, in dots per inch.
EXPORT_DPI = 200

## \brief Filter of the file dialog of `export_view()`.
#
#  \param backend: `str` `pyvista` or `matplotlib`.
#  \return filter: `str` One entry per format, as `PNG image (*.png)`, separated by `;;`.
def export_filter(backend):
    return ";;".join("%s (*.%s)"%(text, ext) for text, ext in EXPORT_FORMATS.get(backend, ()))

## \brief File name of an exported view, with the extension of its format.
#
#  \param path: `str` The name chosen in the file dialog.
#  \param backend: `str` `pyvista` or `matplotlib`.
#  \param selected: `str` The filter selected in the dialog (optional: the first format).
#  \return path: `str` The name, with the extension of the selected format
#  added when it has none of the formats of the library.
#  \exception ValueError If the library cannot export images.
def export_path(path, backend, selected=""):
    formats = EXPORT_FORMATS.get(backend)
    if not formats:
        raise ValueError("the view cannot be exported without pyvista or matplotlib")
    extensions = [ext for text, ext in formats]
    root, ext = os.path.splitext(path)
    ext = ext[1:].lower()
    if ext == "jpeg":
        ext = "jpg"
    if ext == "tiff":
        ext = "tif"
    if ext in extensions:
        return path
    chosen = extensions[0]
    for text, extension in formats:
        if selected.startswith(text):
            chosen = extension
    return path + "." + chosen

## \brief Save the view as an image.
#
#  pyvista saves the rendering at the size of the view (`screenshot()`);
#  matplotlib saves its figure at `EXPORT_DPI` dots per inch, with the
#  background of the view, in PNG, PDF or SVG.
#
#  \param backend: `str` `pyvista` or `matplotlib`.
#  \param drawing: The `pyvista.Plotter` or the matplotlib `Figure` of the view.
#  \param path: `str` The file, with the extension of one of `EXPORT_FORMATS`.
#  \exception ValueError If the format is not one of the library.
def export_view(backend, drawing, path):
    ext = os.path.splitext(path)[1][1:].lower()
    ext = {"jpeg": "jpg", "tiff": "tif"}.get(ext, ext)
    if ext not in [e for t, e in EXPORT_FORMATS.get(backend, ())]:
        raise ValueError("%s cannot save the view as .%s"%(backend, ext))
    if backend == "pyvista":
        drawing.screenshot(path)
    else:
        drawing.savefig(path, dpi=EXPORT_DPI, facecolor=drawing.get_facecolor())
