"""Operators for Membrane Normals."""

import os
import re

import bpy
import numpy as np
from bpy.app.handlers import persistent
from bpy.props import BoolProperty, CollectionProperty, EnumProperty, IntProperty, StringProperty
from bpy.types import Operator, OperatorFileListElement
from bpy_extras.io_utils import ExportHelper, ImportHelper

from . import colorbar, compute, nodes

NORMALS_PREFIX = "Normals - "
FORCES_PREFIX = "Forces - "
COLLECTION_PREFIXES = (NORMALS_PREFIX, FORCES_PREFIX)

# Arrow sets of values of both signs: Gaussian curvature and the principal curvatures
SIGNED_KINDS = ('H_SIGNED', 'GAUSSIAN', 'K_MIN', 'K_MAX')
# Sets of a quantity that does not start at zero: the color range is the span of the values, not 0 to the top
SPAN_KINDS = ('EDGE',)
KIND_LABELS = {'NORMALS': "Normals", 'EDGE': "Edge Length", 'CURVATURE': "Mean Curvature", 'H_SIGNED': "Signed Mean Curvature",
               'GAUSSIAN': "Gaussian Curvature",
               'K_MIN': "Min Curvature", 'K_MAX': "Max Curvature"}

# Forces/<term>_<step>.txt, as written by the simulation's "dump_forces"
FORCE_FILE = re.compile(r"^(?P<term>.+)_(?P<step>\d+)\.txt$")
# Colored arrows below this fraction of the top of the color range are hidden at first ("Hide Below"): a force of
# zero, like that of a bead that does not touch the membrane, is not worth an arrow
CUTOFF_FRACTION = 1e-3
# A painted surface starts this fraction of the mean edge length above the membrane ("Lift"), so the two do not
# fight over the same pixels
PAINT_LIFT_FRACTION = 0.01
# The .obj files have 6 significant digits: a mesh further off than this (fraction of its size) is another state
MESH_TOLERANCE = 2e-5


def _membrane_of(obj):
    """The membrane an object stands for: a RenderReady wireframe or points copy stands for the mesh it was made
    from (measuring the wireframe itself would be nonsense), anything else for itself."""
    original = obj.get("rr_source")
    return original if original is not None and original.type == 'MESH' else obj


def _sources(objs):
    out = []
    for o in objs:
        if o.type != 'MESH' or nodes.arrow_modifier(o) is not None:
            continue
        o = _membrane_of(o)
        if o not in out:
            out.append(o)
    return out


def _arrow_sets(objs):
    return [o for o in objs if nodes.arrow_modifier(o) is not None]


def _target_mesh(context):
    """The membrane the active object stands for: itself, or the source of an arrow set."""
    obj = context.active_object
    if obj is None:
        return None
    if nodes.arrow_modifier(obj) is not None:
        return nodes.source_of(obj)
    return _membrane_of(obj) if obj.type == 'MESH' else None


# ---------------------------------------------------------------------------
# Measuring
# ---------------------------------------------------------------------------

def read_mesh(context, source, use_modifiers, depsgraph=None):
    """Positions, vertex normals, triangles and edges of `source` (object space)."""
    if use_modifiers:
        evaluated = source.evaluated_get(depsgraph or context.evaluated_depsgraph_get())
        mesh = evaluated.to_mesh()
    else:
        if source.mode == 'EDIT':
            source.update_from_editmode()
        mesh = source.data
    try:
        n = len(mesh.vertices)
        V = np.empty(n * 3)
        mesh.vertices.foreach_get("co", V)
        N = np.empty(n * 3)
        mesh.vertex_normals.foreach_get("vector", N)
        mesh.calc_loop_triangles()
        T = np.empty(len(mesh.loop_triangles) * 3, dtype=np.int64)
        mesh.loop_triangles.foreach_get("vertices", T)
        E = np.empty(len(mesh.edges) * 2, dtype=np.int64)
        mesh.edges.foreach_get("vertices", E)
    finally:
        if use_modifiers:
            evaluated.to_mesh_clear()
    return V.reshape(-1, 3), N.reshape(-1, 3), T.reshape(-1, 3), E.reshape(-1, 2)


def measure(context, source, kind, use_modifiers, depsgraph=None, mesh=None):
    """Arrow data for the vertex normals ('NORMALS'), the mean curvature normals ('CURVATURE') or a curvature
    of both signs ('GAUSSIAN', 'K_MIN', 'K_MAX': the arrow is along the normal and the value colours it)."""
    V, N, T, E = mesh if mesh is not None else read_mesh(context, source, use_modifiers, depsgraph)
    if kind == 'CURVATURE':
        h = compute.signed_mean_curvature(V, T, N)
        # the arrow follows the area gradient: along the normal where H > 0, against it where H < 0
        direction = N * np.where(h >= 0.0, 1.0, -1.0)[:, None]
        magnitude = np.abs(h)
    elif kind == 'EDGE':
        direction, magnitude = N, compute.vertex_edge_length(V, E)
    elif kind in SIGNED_KINDS:
        h = compute.signed_mean_curvature(V, T, N)
        if kind == 'H_SIGNED':
            magnitude = h
        else:
            k = compute.gaussian_curvature(V, T)
            if kind == 'GAUSSIAN':
                magnitude = k
            else:
                k_min, k_max = compute.principal_curvatures(h, k)
                magnitude = k_min if kind == 'K_MIN' else k_max
        direction = N
    else:
        direction, magnitude = N, np.zeros(len(V))
    return {"co": V, "normal": N, "direction": direction, "magnitude": magnitude, "faces": T,
            "edge": compute.mean_edge_length(V, T)}


def read_force_file(path):
    """The (n, 3) forces of a Forces/<term>_<step>.txt file."""
    try:
        F = np.loadtxt(path, comments="#", ndmin=2)
    except (OSError, ValueError) as e:
        raise ValueError(f"Cannot read {os.path.basename(path)}: {e}")
    if F.ndim != 2 or F.shape[1] != 3:
        raise ValueError(f"{os.path.basename(path)} does not have 3 numbers per line")
    return F


def measure_force(context, source, path, mesh=None):
    """Arrow data for a force file on the vertices of `source`'s own mesh (the file's vertex order)."""
    F = read_force_file(path)
    V, N, T, E = mesh if mesh is not None else read_mesh(context, source, False)
    if len(F) != len(V):
        raise ValueError(f"{os.path.basename(path)} has {len(F)} forces but {source.name} has {len(V)} "
                         f"vertices: show the mesh saved at that step (membrane_<step>.obj)")
    magnitude = np.linalg.norm(F, axis=1)
    direction = N.copy()                         # a vertex without force keeps a direction
    moving = magnitude > 0.0
    direction[moving] = F[moving] / magnitude[moving, None]
    return {"co": V, "normal": N, "direction": direction, "magnitude": magnitude, "faces": T,
            "edge": compute.mean_edge_length(V, T)}


def mesh_difference(source, force_path, step):
    """How far the mesh of `source` is from the membrane_<step>.obj saved at the same step, as a fraction of
    its size; None when that file is not next to the Forces folder or has another vertex count."""
    obj_path = os.path.join(os.path.dirname(os.path.dirname(force_path)), f"membrane_{step}.obj")
    if not os.path.isfile(obj_path):
        return None
    with open(obj_path) as fh:
        saved = np.array([line.split()[1:4] for line in fh if line.startswith("v ")], dtype=float)
    mesh = source.data
    if len(saved) != len(mesh.vertices) or len(saved) == 0:
        return None
    shown = np.empty(len(saved) * 3)
    mesh.vertices.foreach_get("co", shown)
    extent = float((saved.max(axis=0) - saved.min(axis=0)).max())
    return float(np.abs(shown.reshape(-1, 3) - saved).max()) / max(extent, 1e-30)


def fill_mesh(mesh, data):
    """(Re)write the points, the triangles of the membrane (what a painted surface is made of) and the attributes
    into `mesh`."""
    mesh.clear_geometry()
    mesh.vertices.add(len(data["co"]))
    mesh.vertices.foreach_set("co", data["co"].ravel())
    faces = data.get("faces")
    if faces is not None and len(faces):
        n = len(faces)
        mesh.loops.add(3 * n)
        mesh.loops.foreach_set("vertex_index", np.asarray(faces, dtype=np.int32).ravel())
        mesh.polygons.add(n)
        mesh.polygons.foreach_set("loop_start", np.arange(0, 3 * n, 3, dtype=np.int32))
        mesh.polygons.foreach_set("loop_total", np.full(n, 3, dtype=np.int32))
        mesh.update(calc_edges=True)
    for name, key in ((nodes.NORMAL_ATTR, "normal"), (nodes.DIRECTION_ATTR, "direction")):
        attr = mesh.attributes.new(name, 'FLOAT_VECTOR', 'POINT')
        attr.data.foreach_set("vector", data[key].ravel())
    attr = mesh.attributes.new(nodes.MAGNITUDE_ATTR, 'FLOAT', 'POINT')
    attr.data.foreach_set("value", data["magnitude"])
    mesh.update()


def store_stats(obj, data):
    """min, mean, max of the value, the top of the default colour range (of |value|) and, for a quantity that does not
    start at zero, the bottom of its range."""
    m = data["magnitude"]
    _, fit = compute.default_range(m)
    lo, mean, hi = (float(m.min()), float(m.mean()), float(m.max())) if m.size else (0.0, 0.0, 0.0)
    obj["ne_stats"] = [lo, mean, hi, fit, compute.span_range(m)[0]]


# ---------------------------------------------------------------------------
# Arrow sets
# ---------------------------------------------------------------------------

def _collection_for(context, source, prefix):
    name = prefix + source.name
    coll = bpy.data.collections.get(name)
    if coll is None:
        coll = bpy.data.collections.new(name)
        context.scene.collection.children.link(coll)
    elif coll not in context.scene.collection.children_recursive[:]:
        context.scene.collection.children.link(coll)
    return coll


def make_arrows(context, source, kind, name, data, use_modifiers=False, paint=False, **props):
    """A new arrow set for `source`; `props` become custom properties of the object."""
    mesh = bpy.data.meshes.new(name)
    fill_mesh(mesh, data)
    obj = bpy.data.objects.new(name, mesh)
    prefix = FORCES_PREFIX if kind == 'FORCE' else NORMALS_PREFIX
    _collection_for(context, source, prefix).objects.link(obj)
    obj.parent = source                      # identity local matrix: same place as the membrane
    obj["ne_source"] = source
    obj["ne_kind"] = kind
    obj["ne_use_modifiers"] = use_modifiers
    for key, value in props.items():
        obj[key] = value
    store_stats(obj, data)
    obj.normal_arrows_follow = is_sequence(source)      # a set on an OBJ sequence follows it unless told not to

    mod = obj.modifiers.new(nodes.ARROWS_MOD, 'NODES')
    mod.node_group = nodes.ensure_arrows_group()
    nodes.set_input(mod, "Color by Magnitude", kind != 'NORMALS')
    nodes.set_input(mod, "Paint Surface", paint and kind != 'NORMALS')   # plain normals have no value to paint
    nodes.set_input(mod, "Lift", PAINT_LIFT_FRACTION * data["edge"])
    nodes.set_input(mod, "Length", 1.5 * data["edge"])
    lo, hi = compute.default_range(data["magnitude"])
    if kind in SPAN_KINDS:                       # an edge length does not start at zero: use the span of its values
        lo, hi = compute.span_range(data["magnitude"])
    signed = kind in SIGNED_KINDS
    nodes.set_input(mod, "Range Min", -hi if signed else lo)     # symmetric: zero is the middle of the colormap
    nodes.set_input(mod, "Range Max", hi)
    # a curvature of zero is a result, not a missing force, and an edge length is never "practically zero":
    # nothing is hidden at first
    nodes.set_input(mod, "Hide Below", 0.0 if signed or kind in SPAN_KINDS else CUTOFF_FRACTION * hi)
    nodes.set_input(mod, "Normal Material", nodes.ensure_normal_material())
    nodes.set_input(mod, "Colored Material",
                    nodes.ensure_signed_material() if signed else nodes.ensure_colored_material())
    return obj


def refresh(context, arrows, depsgraph=None, meshes=None):
    """Measure the membrane (or read the force file) again into an existing arrow set. `meshes` is a dict that
    lets several sets of one membrane share one reading of its mesh (the frame handler passes one)."""
    source = nodes.source_of(arrows)
    kind = arrows.get("ne_kind", 'NORMALS')
    use_modifiers = kind != 'FORCE' and bool(arrows.get("ne_use_modifiers", True))
    key = (source.name, use_modifiers)
    if meshes is not None and key not in meshes:
        meshes[key] = read_mesh(context, source, use_modifiers, depsgraph)
    mesh = meshes[key] if meshes is not None else None
    if kind == 'FORCE':
        data = measure_force(context, source, arrows["ne_file"], mesh)
    else:
        data = measure(context, source, kind, use_modifiers, depsgraph, mesh)
    fill_mesh(arrows.data, data)
    store_stats(arrows, data)


# ---------------------------------------------------------------------------
# Following the frames (an OBJ sequence, or any other animation of the mesh)
# ---------------------------------------------------------------------------

def is_sequence(obj):
    """True when `obj` is an object of the OBJ-sequence add-on (the Stop-Motion-OBJ extension)."""
    return bool(getattr(getattr(obj, "smo_sequence", None), "is_sequence", False))


def _natural_key(name):
    return [int(c) if c.isdigit() else c.lower() for c in re.split(r"(\d+)", name)]


def step_of_frame(source, frame):
    """The simulation step (the number in membrane_<step>.obj) of the OBJ file the sequence shows at `frame`, or None."""
    seq = source.smo_sequence
    try:
        names = sorted((n for n in os.listdir(bpy.path.abspath(seq.directory))
                        if n.lower().endswith(".obj") and n.lower().startswith(seq.prefix.lower())), key=_natural_key)
    except OSError:
        return None
    if not names:
        return None
    index = max(0, min((frame - seq.frame_start) // max(1, seq.frame_step), len(names) - 1))
    match = re.search(r"(\d+)\.obj$", names[index], re.I)
    return int(match.group(1)) if match else None


def force_file_at(arrows, frame):
    """The force file of the same term at the step the sequence shows at `frame`, or None if there is none."""
    source = nodes.source_of(arrows)
    if source is None or not is_sequence(source):
        return None
    step = step_of_frame(source, frame)
    if step is None:
        return None
    path = os.path.join(os.path.dirname(str(arrows["ne_file"])), f"{arrows['ne_term']}_{step}.txt")
    return (path, step) if os.path.isfile(path) else None


def follow_frame(context, arrows, frame, depsgraph, meshes):
    """Bring a following set to `frame`: its force file for that step (forces), then measure again."""
    if arrows.get("ne_kind") == 'FORCE':
        found = force_file_at(arrows, frame)
        if found is None:
            return                              # no force file for this step: keep what it shows
        arrows["ne_file"], arrows["ne_step"] = found
    refresh(context, arrows, depsgraph, meshes)


@persistent
def on_frame_change(scene, depsgraph=None):
    """frame_change_post: every set with "Follow the Frames" measures the membrane of the new frame. After the
    OBJ-sequence add-on, which rewrites its mesh in frame_change_pre."""
    followers = [o for o in bpy.data.objects if o.normal_arrows_follow and nodes.arrow_modifier(o) is not None]
    if not followers:
        return
    meshes = {}                                 # one reading of each membrane for all the sets on it
    for arrows in followers:
        if nodes.source_of(arrows) is None:
            continue
        try:
            follow_frame(bpy.context, arrows, scene.frame_current, depsgraph, meshes)
        except Exception as e:                  # never stop playback or a render over one set
            print(f"[Membrane Normals] {arrows.name}: {e}")


def _follow_changed(self, context):
    """Switching Follow on brings the set to the current frame at once."""
    if self.normal_arrows_follow and nodes.arrow_modifier(self) is not None and nodes.source_of(self) is not None:
        try:
            follow_frame(context, self, context.scene.frame_current, None, {})
        except Exception as e:
            print(f"[Membrane Normals] {self.name}: {e}")


def _select_only(context, obj):
    for o in context.selected_objects:
        o.select_set(False)
    obj.select_set(True)
    context.view_layer.objects.active = obj


class NA_OT_add(Operator):
    """Add arrows for the normals or a curvature of the selected membrane meshes, in their own collection"""
    bl_idname = "normal_arrows.add"
    bl_label = "Add Arrows"
    bl_options = {'REGISTER', 'UNDO'}

    kind: EnumProperty(
        name="Kind", default='NORMALS',
        items=[('NORMALS', "Normals", "Vertex normals, one length and one color"),
               ('EDGE', "Edge Length", "Mean length of the edges that meet at the vertex"),
               ('CURVATURE', "Mean Curvature", "Mean curvature normals (area gradient), colored by |H|"),
               ('H_SIGNED', "Signed Mean Curvature", "Mean curvature H with its sign (positive where the surface "
                                                     "curves away from the normal, like a sphere with outward normals)"),
               ('GAUSSIAN', "Gaussian Curvature", "The Gaussian curvature K"),
               ('K_MIN', "Min Curvature", "The smaller principal curvature"),
               ('K_MAX', "Max Curvature", "The larger principal curvature")])
    paint: BoolProperty(
        name="Paint Surface", default=False, options={'SKIP_SAVE'},
        description="Paint the membrane surface with the colormap instead of drawing arrows. "
                    "Not given: what the checkbox of the panel says")
    use_modifiers: BoolProperty(
        name="Use Modifiers", default=True,
        description="Take the mesh as evaluated (a slicer cut, subdivision, ...) instead of the base mesh")

    def execute(self, context):
        paint = self.paint if self.properties.is_property_set("paint") else context.window_manager.normal_arrows_paint
        sources = _sources(context.selected_objects)
        if not sources:
            # an arrow set is active: add the other kind for its membrane
            source = _target_mesh(context)
            sources = [source] if source is not None else []
        if not sources:
            self.report({'ERROR'}, "Select a membrane mesh first")
            return {'CANCELLED'}

        made = None
        for source in sources:
            existing = [o for o in nodes.arrow_sets_of(source) if o.get("ne_kind") == self.kind]
            if existing:
                made = existing[0]
                self.report({'INFO'}, f"{made.name} already exists: updated it")
                refresh(context, made)
                if paint and self.kind != 'NORMALS':
                    nodes.set_input(nodes.arrow_modifier(made), "Paint Surface", True)
            else:
                data = measure(context, source, self.kind, self.use_modifiers)
                made = make_arrows(context, source, self.kind, f"{source.name} {KIND_LABELS[self.kind]}", data,
                                   use_modifiers=self.use_modifiers, paint=paint)
        _select_only(context, made)
        return {'FINISHED'}


class NA_OT_load_forces(Operator, ImportHelper):
    """Load force files written by the simulation ("dump_forces") as arrows on the active membrane"""
    bl_idname = "normal_arrows.load_forces"
    bl_label = "Load Forces"
    bl_options = {'REGISTER', 'UNDO'}

    filename_ext = ".txt"
    filter_glob: StringProperty(default="*.txt", options={'HIDDEN'})
    files: CollectionProperty(type=OperatorFileListElement, options={'HIDDEN', 'SKIP_SAVE'})
    directory: StringProperty(subtype='DIR_PATH', options={'HIDDEN'})
    all_terms: BoolProperty(
        name="All Terms of This Step", default=False,
        description="Also load every other <term>_<step>.txt of the same step found in that folder")
    paint: BoolProperty(
        name="Paint Surface", default=False,
        description="Paint the membrane surface with the force magnitude instead of drawing arrows")

    def invoke(self, context, event):
        self.paint = context.window_manager.normal_arrows_paint     # the checkbox of the panel
        return super().invoke(context, event)

    @classmethod
    def poll(cls, context):
        return _target_mesh(context) is not None

    def paths(self):
        folder = bpy.path.abspath(self.directory) if self.directory else os.path.dirname(self.filepath)
        chosen = [os.path.join(folder, f.name) for f in self.files if f.name] or [self.filepath]
        if self.all_terms:
            steps = {m.group("step") for m in map(FORCE_FILE.match, map(os.path.basename, chosen)) if m}
            for name in sorted(os.listdir(folder)):
                m = FORCE_FILE.match(name)
                if m and m.group("step") in steps and os.path.join(folder, name) not in chosen:
                    chosen.append(os.path.join(folder, name))
        return chosen

    def execute(self, context):
        source = _target_mesh(context)
        if source is None:
            self.report({'ERROR'}, "Select the membrane mesh first")
            return {'CANCELLED'}
        made = []
        for path in self.paths():
            match = FORCE_FILE.match(os.path.basename(path))
            if not match:
                self.report({'WARNING'}, f"{os.path.basename(path)}: not named <term>_<step>.txt, skipped")
                continue
            term, step = match.group("term"), int(match.group("step"))
            try:
                data = measure_force(context, source, path)
            except ValueError as e:
                self.report({'ERROR'}, str(e))
                continue
            off = mesh_difference(source, path, step)
            if off is not None and off > MESH_TOLERANCE:
                self.report({'WARNING'}, f"{source.name} differs from membrane_{step}.obj by {off:.1e} of its size: "
                                         f"is the mesh on the frame of step {step}?")
            existing = [o for o in nodes.arrow_sets_of(source)
                        if o.get("ne_kind") == 'FORCE' and o.get("ne_term") == term and o.get("ne_step") == step]
            if existing:
                obj = existing[0]
                obj["ne_file"] = path
                fill_mesh(obj.data, data)
                store_stats(obj, data)
                if self.paint:
                    nodes.set_input(nodes.arrow_modifier(obj), "Paint Surface", True)
            else:
                obj = make_arrows(context, source, 'FORCE', f"{source.name} {term} {step}", data,
                                  paint=self.paint, ne_file=path, ne_term=term, ne_step=step)
            made.append(obj)
        if not made:
            return {'CANCELLED'}
        _select_only(context, made[0])
        self.report({'INFO'}, f"Loaded {len(made)} force set(s) on {source.name}")
        return {'FINISHED'}


class _ArrowOp(Operator):
    @classmethod
    def poll(cls, context):
        return nodes.arrow_modifier(context.active_object) is not None

    def modifier(self, context):
        return nodes.arrow_modifier(context.active_object)


class NA_OT_update(_ArrowOp):
    """Measure the membrane again (after a frame change or an edit), or read the force file again, and rebuild the arrows"""
    bl_idname = "normal_arrows.update"
    bl_label = "Update from Mesh"
    bl_options = {'REGISTER', 'UNDO'}

    def execute(self, context):
        done = 0
        for arrows in _arrow_sets(set(context.selected_objects) | {context.active_object}):
            if nodes.source_of(arrows) is None:
                self.report({'WARNING'}, f"{arrows.name}: its membrane was deleted")
                continue
            try:
                refresh(context, arrows)
            except ValueError as e:
                self.report({'ERROR'}, str(e))
                continue
            done += 1
        self.report({'INFO'}, f"Updated {done} arrow set(s)")
        return {'FINISHED'} if done else {'CANCELLED'}


class NA_OT_fit_range(_ArrowOp):
    """Set the colour range from the values of this set: 0 to the 98th percentile of |value|, minus that to plus it for curvatures of both signs, or the 2nd to the 98th percentile for an edge length"""
    bl_idname = "normal_arrows.fit_range"
    bl_label = "Fit Range"
    bl_options = {'REGISTER', 'UNDO'}

    def execute(self, context):
        stats = context.active_object.get("ne_stats")
        if stats is None:
            return {'CANCELLED'}
        kind = context.active_object.get("ne_kind")
        low = -stats[3] if kind in SIGNED_KINDS else (stats[4] if kind in SPAN_KINDS and len(stats) > 4 else 0.0)
        nodes.set_input(self.modifier(context), "Range Min", low)
        nodes.set_input(self.modifier(context), "Range Max", stats[3])
        return {'FINISHED'}


class NA_OT_colormap(Operator):
    """Choose the colormap of this arrow set (shared by the sets that use the same material)"""
    bl_idname = "normal_arrows.colormap"
    bl_label = "Colormap"
    bl_options = {'REGISTER', 'UNDO'}

    colormap: EnumProperty(name="Colormap",
                           items=[(k, v[0], "") for k, v in nodes.COLORMAPS.items()])

    def execute(self, context):
        mod = nodes.arrow_modifier(context.active_object)
        mat = nodes.get_input(mod, "Colored Material") if mod is not None else None
        nodes.set_colormap(mat if mat is not None else nodes.ensure_colored_material(), self.colormap)
        return {'FINISHED'}


class NA_OT_invert_colormap(Operator):
    """Reverse this set's colormap so it runs the other way (shared by the sets that use the same material; it stays
    reversed when you choose another colormap)"""
    bl_idname = "normal_arrows.invert_colormap"
    bl_label = "Invert Colormap"
    bl_options = {'REGISTER', 'UNDO'}

    @classmethod
    def poll(cls, context):
        mod = nodes.arrow_modifier(context.active_object)
        return mod is not None and bool(nodes.get_input(mod, "Color by Magnitude"))

    def execute(self, context):
        mod = nodes.arrow_modifier(context.active_object)
        mat = nodes.get_input(mod, "Colored Material") or nodes.ensure_colored_material()
        reversed_now = nodes.invert_colormap(mat)
        self.report({'INFO'}, f"{mat.name}: colormap {'reversed' if reversed_now else 'back to normal'}")
        return {'FINISHED'}


def quantity_title(obj):
    """What the colors of an arrow set stand for, for the title of the colorbar."""
    kind = obj.get("ne_kind", 'NORMALS')
    if kind == 'FORCE':
        return f"{str(obj.get('ne_term', 'Force')).replace('_', ' ')} force |F|"
    return {'EDGE': "Edge length (mean at the vertex)", 'CURVATURE': "Mean curvature |H|", 'H_SIGNED': "Mean curvature H", 'GAUSSIAN': "Gaussian curvature K",
            'K_MIN': "Min principal curvature", 'K_MAX': "Max principal curvature"}.get(kind, "Value")


class NA_OT_export_colorbar(Operator, ExportHelper):
    """Write the colorbar of this set (its colormap and range) as an SVG, and its colors as a JSON file for matplotlib"""
    bl_idname = "normal_arrows.export_colorbar"
    bl_label = "Export Colorbar"

    filename_ext = ".svg"
    filter_glob: StringProperty(default="*.svg", options={'HIDDEN'})
    orientation: EnumProperty(
        name="Orientation", default='VERTICAL',
        items=[('VERTICAL', "Vertical", "Smallest value at the bottom"),
               ('HORIZONTAL', "Horizontal", "Smallest value at the left")])
    title: StringProperty(
        name="Title", default="", description="Text above the bar. Empty: the quantity of the set")
    ticks: IntProperty(
        name="Ticks", default=5, min=2, max=12,
        description="About how many labeled ticks (at round values inside the range)")
    write_json: BoolProperty(
        name="Also Write the Colors (.json)", default=True,
        description="Next to the SVG: the 256 colors, the range and the quantity, to build the same colorbar in matplotlib")

    @classmethod
    def poll(cls, context):
        mod = nodes.arrow_modifier(context.active_object)
        return mod is not None and bool(nodes.get_input(mod, "Color by Magnitude"))

    def invoke(self, context, event):
        self.filepath = f"{context.active_object.name.replace(' ', '_')}_colorbar.svg"
        return super().invoke(context, event)

    def execute(self, context):
        obj = context.active_object
        mod = nodes.arrow_modifier(obj)
        mat = nodes.get_input(mod, "Colored Material") or nodes.ensure_colored_material()
        lo, hi = nodes.get_input(mod, "Range Min"), nodes.get_input(mod, "Range Max")
        colors = nodes.colormap_colors(mat, 256)
        title = self.title or quantity_title(obj)

        path = bpy.path.abspath(self.filepath)
        if not path.lower().endswith(".svg"):
            path += ".svg"
        with open(path, "w", encoding="utf-8") as f:
            f.write(colorbar.svg(colors, lo, hi, title, horizontal=self.orientation == 'HORIZONTAL',
                                 n_ticks=self.ticks))
        written = [path]
        if self.write_json:
            json_path = os.path.splitext(path)[0] + ".json"
            payload = colorbar.data(colors, lo, hi, title, obj.get("ne_kind", 'NORMALS'), str(mat.get("na_colormap", "")))
            with open(json_path, "w", encoding="utf-8") as f:
                f.write(colorbar.dumps(payload))
            written.append(json_path)
        self.report({'INFO'}, f"Colorbar from {lo:.4g} to {hi:.4g}: " + ", ".join(os.path.basename(w) for w in written))
        return {'FINISHED'}


class NA_OT_toggle_membrane(_ArrowOp):
    """Hide or show the membrane's own surface (render and viewport). A painted surface sits just above the membrane, so
    from inside a cut the membrane's surface hides it: hide the membrane and the paint shows on both sides. The membrane
    is not deleted: the sets, the RenderReady copies and an OBJ sequence keep working (RenderReady: Show the Mesh)"""
    bl_idname = "normal_arrows.toggle_membrane"
    bl_label = "Hide the Membrane"
    bl_options = {'REGISTER', 'UNDO'}

    @classmethod
    def poll(cls, context):
        return nodes.source_of(context.active_object) is not None

    def execute(self, context):
        source = nodes.source_of(context.active_object)
        hide = not source.hide_render
        source.hide_render = hide
        try:
            source.hide_set(hide)
        except RuntimeError:
            pass
        self.report({'INFO'}, f"{source.name}: {'hidden' if hide else 'shown'}")
        return {'FINISHED'}


class NA_OT_delete(_ArrowOp):
    """Delete this arrow set (the membrane stays)"""
    bl_idname = "normal_arrows.delete"
    bl_label = "Delete Arrows"
    bl_options = {'REGISTER', 'UNDO'}

    def execute(self, context):
        obj = context.active_object
        source = nodes.source_of(obj)
        colls = [c for c in obj.users_collection if c.name.startswith(COLLECTION_PREFIXES)]
        mesh = obj.data
        bpy.data.objects.remove(obj)
        if mesh.users == 0:
            bpy.data.meshes.remove(mesh)
        for coll in colls:
            if not coll.objects and not coll.children:
                bpy.data.collections.remove(coll)
        if source is not None:
            _select_only(context, source)
        return {'FINISHED'}


CLASSES = (
    NA_OT_add,
    NA_OT_load_forces,
    NA_OT_update,
    NA_OT_fit_range,
    NA_OT_colormap,
    NA_OT_invert_colormap,
    NA_OT_export_colorbar,
    NA_OT_toggle_membrane,
    NA_OT_delete,
)
