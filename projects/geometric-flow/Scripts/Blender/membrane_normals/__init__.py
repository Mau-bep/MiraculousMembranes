"""Membrane Normals: render-ready normal, curvature and force arrows for a membrane mesh."""

bl_info = {
    "name": "Membrane Normals",
    "author": "Mau",
    "version": (0, 4, 0),
    "blender": (4, 2, 0),
    "location": "3D Viewport > Sidebar > Normals",
    "description": "Arrows for the normals, mean, Gaussian and principal curvatures or the dumped simulation forces of a mesh, colour coded",
    "category": "Object",
}

import bpy

from . import nodes, ops, ui


def register():
    for cls in ops.CLASSES + ui.CLASSES:
        bpy.utils.register_class(cls)
    bpy.types.Object.normal_arrows_follow = bpy.props.BoolProperty(
        name="Follow the Frames", default=False, update=ops._follow_changed,
        description="Measure the membrane again on every frame change (an OBJ sequence, or anything else that moves "
                    "the mesh); force sets take the force file of the step the sequence shows. The color range stays "
                    "as it is")
    bpy.app.handlers.frame_change_post.append(ops.on_frame_change)
    bpy.types.WindowManager.normal_arrows_paint = bpy.props.BoolProperty(
        name="Paint the Surface", default=False,
        description="New curvature and force sets paint the membrane surface with the colormap instead of drawing "
                    "arrows (a set can be switched afterwards with its own Paint Surface checkbox)")


def unregister():
    del bpy.types.WindowManager.normal_arrows_paint
    if ops.on_frame_change in bpy.app.handlers.frame_change_post:
        bpy.app.handlers.frame_change_post.remove(ops.on_frame_change)
    del bpy.types.Object.normal_arrows_follow
    for cls in reversed(ops.CLASSES + ui.CLASSES):
        bpy.utils.unregister_class(cls)
