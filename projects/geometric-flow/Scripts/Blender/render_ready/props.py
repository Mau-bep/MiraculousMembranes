"""The settings RenderReady keeps on the source object."""

import bpy
from bpy.props import BoolProperty, FloatProperty, PointerProperty
from bpy.types import PropertyGroup

from . import nodes


def _apply(self, context):
    nodes.apply_settings(self.id_data)


def _get_show_mesh(self):
    return not self.id_data.hide_render


def _set_show_mesh(self, value):
    """Hide or show the original surface in the render and in the viewport: the one switch both add-ons use."""
    obj = self.id_data
    obj.hide_render = not value
    try:
        obj.hide_set(not value)
    except RuntimeError:                      # the object is not in this view layer
        pass


class RR_Settings(PropertyGroup):
    show_mesh: BoolProperty(
        name="Show the Mesh", default=True, get=_get_show_mesh, set=_set_show_mesh,
        description="Show the original surface. Off hides it from the render and the viewport (the wireframe, the points "
                    "and anything painted on the membrane stay): a painted surface then shows from the inside of a cut as "
                    "well, instead of the original's surface hiding it. The original is not deleted, so the copies, the "
                    "sequence and the paint keep working")
    wire_material: PointerProperty(
        name="Wire Material", type=bpy.types.Material, update=_apply,
        description="Material of the wireframe and of the points")
    mesh_material: PointerProperty(
        name="Mesh Material", type=bpy.types.Material, update=_apply,
        description="Material of the original mesh")
    wire_width: FloatProperty(
        name="Wire Width", default=0.01, min=0.0, soft_max=1.0, precision=4, subtype='DISTANCE', update=_apply,
        description="Thickness of the wireframe")
    even_thickness: BoolProperty(
        name="Even Thickness", default=False, update=_apply,
        description="Wireframe Even Thickness: keeps the wire width constant at sharp corners, but on the thin sliver triangles a cut leaves "
                    "(Membrane Slicer) it throws wire vertices far off the surface: long stray lines. Leave it off for cut membranes")
    point_radius: FloatProperty(
        name="Point Radius", default=0.02, min=0.0, soft_max=1.0, precision=4, subtype='DISTANCE', update=_apply,
        description="Radius of the points")
