"""Sidebar panel for Membrane Normals."""

import os

import bpy
import numpy as np
from bpy.types import Panel

from . import nodes


class NA_PT_main(Panel):
    bl_label = "Membrane Normals"
    bl_idname = "NA_PT_main"
    bl_space_type = 'VIEW_3D'
    bl_region_type = 'UI'
    bl_category = "Normals"

    def draw(self, context):
        layout = self.layout
        obj = context.active_object
        mod = nodes.arrow_modifier(obj)

        layout.prop(context.window_manager, "normal_arrows_paint", icon='BRUSH_DATA')
        col = layout.column(align=True)
        row = col.row(align=True)
        row.operator("normal_arrows.add", text="Normals", icon='ORIENTATION_NORMAL').kind = 'NORMALS'
        row.operator("normal_arrows.add", text="Mean Curvature", icon='FORCE_FORCE').kind = 'CURVATURE'
        row = col.row(align=True)
        row.operator("normal_arrows.add", text="Signed H").kind = 'H_SIGNED'
        row.operator("normal_arrows.add", text="Gaussian").kind = 'GAUSSIAN'
        row = col.row(align=True)
        row.operator("normal_arrows.add", text="Min k").kind = 'K_MIN'
        row.operator("normal_arrows.add", text="Max k").kind = 'K_MAX'
        col.operator("normal_arrows.add", text="Edge Length", icon='EDGESEL').kind = 'EDGE'
        col.operator("normal_arrows.load_forces", text="Load Forces", icon='IMPORT')
        if mod is None:
            layout.label(text="Select membrane meshes, then add arrows", icon='INFO')
            return

        kind = obj.get("ne_kind", 'NORMALS')
        source = nodes.source_of(obj)
        layout.label(text=f"On {source.name if source else 'a deleted mesh'}", icon='MESH_DATA')
        if kind == 'FORCE':
            layout.label(text=f"{obj.get('ne_term')}, step {obj.get('ne_step')}: "
                              f"{os.path.basename(str(obj.get('ne_file')))}", icon='FILE_TEXT')

        layout.prop(obj, "normal_arrows_follow", icon='TIME')
        colored = bool(nodes.get_input(mod, "Color by Magnitude"))
        painting = colored and bool(nodes.get_input(mod, "Paint Surface"))
        if colored and nodes.input_identifier(mod, "Paint Surface") is not None:
            nodes.draw_input(layout, mod, "Paint Surface", icon='BRUSH_DATA')

        if painting:
            nodes.draw_input(layout, mod, "Lift")
            if source is not None:
                hidden = source.hide_render
                layout.operator("normal_arrows.toggle_membrane", icon='HIDE_ON' if hidden else 'HIDE_OFF',
                                text="Membrane Hidden" if hidden else "Hide the Membrane", depress=hidden)
        else:
            col = layout.column(align=True)
            nodes.draw_input(col, mod, "Offset")
            nodes.draw_input(col, mod, "Length")
            nodes.draw_input(col, mod, "Thickness")
            nodes.draw_input(col, mod, "Head Length")
            nodes.draw_input(col, mod, "Flip")
            if colored:
                nodes.draw_input(col, mod, "Size by Magnitude")

            col = layout.column(align=True)
            nodes.draw_input(col, mod, "Density", slider=True)
            if nodes.get_input(mod, "Density") < 1.0:
                nodes.draw_input(col, mod, "Seed")

        if colored:
            symbol = {'FORCE': "|F|", 'EDGE': "edge length", 'H_SIGNED': "H", 'GAUSSIAN': "K", 'K_MIN': "k min", 'K_MAX': "k max"}.get(kind, "|H|")
            box = layout.box()
            box.label(text=f"Color by {symbol}")
            row = box.row(align=True)
            nodes.draw_input(row, mod, "Range Min", text="Min")
            nodes.draw_input(row, mod, "Range Max", text="Max")
            if not painting:
                nodes.draw_input(box, mod, "Hide Below")
            box.operator("normal_arrows.fit_range", icon='FULLSCREEN_ENTER')
            mat = nodes.get_input(mod, "Colored Material")
            key = mat.get("na_colormap") if mat is not None else None
            row = box.row(align=True)
            row.operator_menu_enum("normal_arrows.colormap", "colormap",
                                   text=nodes.COLORMAPS[key][0] if key in nodes.COLORMAPS else "Colormap")
            row.operator("normal_arrows.invert_colormap", text="Invert", icon='ARROW_LEFTRIGHT',
                         depress=bool(mat is not None and mat.get("na_invert")))
            box.operator("normal_arrows.export_colorbar", icon='EXPORT')
            stats = obj.get("ne_stats")
            if stats is not None:
                box.label(text=f"Mesh {symbol}: {stats[0]:.3g} to {stats[2]:.3g}")
                cutoff = nodes.get_input(mod, "Hide Below")
                if cutoff and not painting:
                    values = np.empty(len(obj.data.vertices))
                    obj.data.attributes[nodes.MAGNITUDE_ATTR].data.foreach_get("value", values)
                    hidden = int(np.count_nonzero(np.abs(values) < cutoff))
                    box.label(text=f"Hidden below the cutoff: {hidden} of {len(values)}",
                              icon='INFO' if hidden == len(values) else 'NONE')
            view = context.scene.view_settings
            if view.view_transform != 'Standard':
                box.label(text="Not Standard: colors shift", icon='ERROR')
                box.prop(view, "view_transform", text="")

        row = layout.row(align=True)
        row.operator("normal_arrows.update", text="Reload File" if kind == 'FORCE' else "Update from Mesh",
                     icon='FILE_REFRESH')
        row.operator("normal_arrows.delete", text="", icon='TRASH')


CLASSES = (NA_PT_main,)
