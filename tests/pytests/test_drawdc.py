"""
DrawDC and DrawElements in the webgui: the data that is sent to the webgui (without drawing it).
With fneg = None or fpos = None only the other part of the domain is drawn, DrawElements draws
only the given elements.
"""
import base64
import numpy as np
import pytest
from ngsolve import *
from ngsolve.meshes import MakeStructured2DMesh, MakeStructured3DMesh
from xfem import *

ngsglobals.msg_level = 1


def webgui_draw_dc(*args, **kwargs):
    webgui = pytest.importorskip("ngsolve.webgui")
    return MakeDiscontinuousDraw(webgui.Draw)(*args, show=False, **kwargs)


def webgui_draw_elements(*args, **kwargs):
    webgui = pytest.importorskip("ngsolve.webgui")
    return MakeElementsDraw(webgui.Draw)(*args, show=False, **kwargs)


def hidden_elements(scene):
    """The surface elements without a number as function value in the first vertex"""
    data = base64.b64decode(scene.GetData()["Bezier_trig_points"][0])
    return np.isnan(np.frombuffer(data, dtype=np.float32).reshape(-1, 4)[:, 3])


def test_one_part_of_the_domain_is_drawn():
    mesh = MakeStructured2DMesh(quads=False, nx=8, ny=8)
    center = Parameter(0.5)
    levelset = sqrt((x - center)**2 + (y - 0.5)**2) - 0.3
    lsetp1 = GridFunction(H1(mesh, order=1))
    InterpolateToP1(levelset, lsetp1)
    ci = CutInfo(mesh, lsetp1)
    f = 300 + 100 * x

    scene = webgui_draw_dc(lsetp1, f, None, mesh, "f")
    data = scene.GetData()
    # the fragment shader discards the pixels where the level set function is positive ...
    assert "discard" in data["user_eval_function"] and data["gui_settings"]["eval"] == 0
    # ... the elements without a negative part are not drawn at all ...
    assert list(~hidden_elements(scene)) == list(ci.GetElementsOfType(HASNEG))
    # ... and the color map is that of the function in the drawn part: 0.25 <= x <= 0.75
    assert (data["funcmin"], data["funcmax"]) == pytest.approx((325, 375))

    # the same for the other part and for the norm of a function with two components
    scene = webgui_draw_dc(lsetp1, None, CF((3 * x, 4 * x)), mesh, "f")
    data = scene.GetData()
    assert data["gui_settings"]["eval"] == 3
    assert list(~hidden_elements(scene)) == list(ci.GetElementsOfType(HASPOS))
    assert (data["funcmin"], data["funcmax"]) == pytest.approx((0, 5))

    # Redraw follows the level set function
    scene = webgui_draw_dc(lsetp1, f, None, mesh, "f")
    center.Set(0.375)
    InterpolateToP1(levelset, lsetp1)
    ci.Update(lsetp1)
    scene.Redraw()
    assert list(~hidden_elements(scene)) == list(ci.GetElementsOfType(HASNEG))
    assert scene.GetData()["funcmax"] == pytest.approx(362.5)

    # level set functions that are not piecewise linear, quadrilaterals
    mesh = MakeStructured2DMesh(quads=True, nx=8, ny=8)
    scene = webgui_draw_dc(levelset, f, None, mesh, "f")
    hidden = hidden_elements(scene)
    assert 0 < np.count_nonzero(hidden) < len(hidden) == 2 * mesh.ne

    # the elements that are drawn can be given
    active_elements = BitArray(mesh.ne)
    active_elements.Set()
    scene = webgui_draw_dc(levelset, f, None, mesh, "f", active_elements=active_elements)
    assert not any(hidden_elements(scene))
    active_elements[0:8] = False
    assert np.count_nonzero(hidden_elements(scene)) == 2 * 8


def test_one_part_of_the_domain_is_drawn_3d():
    mesh = MakeStructured3DMesh(hexes=False, nx=4, ny=4, nz=4)
    lsetp1 = GridFunction(H1(mesh, order=1))
    InterpolateToP1(x - 0.375, lsetp1)
    scene = webgui_draw_dc(lsetp1, x, None, mesh, "f")
    data = scene.GetData()
    assert (data["funcmin"], data["funcmax"]) == pytest.approx((0, 0.375))
    # 2 * 4 * 4 surface elements on each side, 4 * 2 * 4 * 2 with x < 0.5 on the other sides
    assert np.count_nonzero(~hidden_elements(scene)) == 32 + 64


def test_both_parts_of_the_domain_are_drawn():
    mesh = MakeStructured2DMesh(quads=False, nx=8, ny=8)
    scene = webgui_draw_dc(x - 0.47, 1 + y, 4 - x, mesh, "f")
    data = scene.GetData()
    assert data["user_eval_function"] == "value.x>0.0?value.y:value.z"
    assert not any(hidden_elements(scene))
    # color map of the drawn function, not that of its components and the level set function
    assert (data["funcmin"], data["funcmax"]) == pytest.approx((1, 3.5))


def test_without_webgui():
    """Parts of the domain are not hidden: the function is zero there"""
    mesh = MakeStructured2DMesh(quads=False, nx=2, ny=2)
    draw_dc = MakeDiscontinuousDraw(Draw)
    draw_dc(x - 0.5, 1 + y, None, mesh, "f")
    draw_dc(x - 0.5, None, CF((x, y)), mesh, "g", active_elements=BitArray(mesh.ne))


def test_elements_are_drawn():
    mesh = MakeStructured2DMesh(quads=False, nx=8, ny=8)
    lsetp1 = GridFunction(H1(mesh, order=1))
    InterpolateToP1(sqrt((x - 0.5)**2 + (y - 0.5)**2) - 0.3, lsetp1)
    ci = CutInfo(mesh, lsetp1)
    elements = ci.GetElementsOfType(HASNEG)

    # the elements in one color: the mesh lines of all elements are drawn, the fragment
    # shader discards the pixels of the other elements
    scene = webgui_draw_elements(elements, mesh, "elements")
    data = scene.GetData()
    assert "discard" in data["user_eval_function"] and data["gui_settings"]["eval"] == 0
    assert not any(hidden_elements(scene))
    assert (data["funcmin"], data["funcmax"], data["autoscale"]) == (0, 1, False)

    # a function on the elements: only these elements are drawn
    scene = webgui_draw_elements(elements, mesh, "f", function=300 + 100 * x)
    data = scene.GetData()
    assert list(~hidden_elements(scene)) == list(elements)
    # color map of the function on these elements: 0.125 <= x <= 0.875
    assert (data["funcmin"], data["funcmax"]) == pytest.approx((312.5, 387.5))
    # ... also the mesh lines of the other elements
    scene = webgui_draw_elements(elements, mesh, "f", function=300 + 100 * x, whole_mesh=True)
    assert not any(hidden_elements(scene))

    # the norm of a function with two components
    scene = webgui_draw_elements(elements, mesh, "f", function=CF((3 * x, 4 * x)))
    data = scene.GetData()
    assert data["gui_settings"]["eval"] == 3
    assert (data["funcmin"], data["funcmax"]) == pytest.approx((0.625, 4.375))

    # Redraw follows the elements
    scene = webgui_draw_elements(elements, mesh, "f", function=x)
    elements[:] = False
    elements[0] = True
    scene.Redraw()
    assert list(~hidden_elements(scene)) == list(elements)


def test_elements_are_drawn_3d():
    mesh = MakeStructured3DMesh(hexes=False, nx=4, ny=4, nz=4)
    lsetp1 = GridFunction(H1(mesh, order=1))
    InterpolateToP1(x - 0.375, lsetp1)
    elements = CutInfo(mesh, lsetp1).GetElementsOfType(HASNEG)
    scene = webgui_draw_elements(elements, mesh, "f", function=x)
    data = scene.GetData()
    assert (data["funcmin"], data["funcmax"]) == pytest.approx((0, 0.5))
    # the surface elements with x < 0.5 (as in test_one_part_of_the_domain_is_drawn_3d)
    assert np.count_nonzero(~hidden_elements(scene)) == 32 + 64


def test_elements_without_webgui():
    """The other elements are not hidden: the function is zero there"""
    mesh = MakeStructured2DMesh(quads=False, nx=2, ny=2)
    draw_elements = MakeElementsDraw(Draw)
    elements = BitArray(mesh.ne)
    elements[:] = False
    elements[0] = True
    draw_elements(elements, mesh, "elements")
    draw_elements(elements, mesh, "g", function=CF((x, y)))
