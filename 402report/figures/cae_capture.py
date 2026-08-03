"""
Open modelABQ.odb in Abaqus/CAE viewport, configure a contour plot
of S11 on the deformed configuration, show mesh edges and a
bottom-located colour bar, then export a high-resolution PNG that
the LaTeX report imports verbatim.

Run:
    abaqus cae noGUI=cae_capture.py -- <odb_path> <out_png>
or, with default arguments,
    abaqus cae noGUI=cae_capture.py
"""

import os
import sys

# default paths if arguments are missing
ROOT = r'C:\Users\lenovo\Desktop\402report'
ODB_DEFAULT = os.path.join(ROOT, 'abaqus_runs', 'modelABQ.odb')
OUT_DEFAULT = os.path.join(ROOT, 'figures', 's11_cae')

# parse trailing arguments after a '--' delimiter (Abaqus convention)
extra = []
if '--' in sys.argv:
    extra = sys.argv[sys.argv.index('--') + 1:]
odb_path = extra[0] if len(extra) >= 1 else ODB_DEFAULT
out_stem = extra[1] if len(extra) >= 2 else OUT_DEFAULT

from abaqus import session, mdb
from abaqusConstants import (
    OFF, ON, CONTOURS_ON_DEF, DEFORMED, NODAL, INTEGRATION_POINT,
    DISCRETE, SPECTRUM, CONTINUOUS, BANDED, QUILT, ISOSURFACE,
    FIXED, SCIENTIFIC,
    BOTTOM, RIGHT, AS_IS, FEATURE, COMPONENT, INVARIANT,
    PARALLEL, PERSPECTIVE,
    ABSOLUTE, RELATIVE,
    PNG, VERY_THIN, THIN, MEDIUM, THICK, LARGE,
)
import visualization

# --- open the ODB and grab a viewport -------------------------------------
odb = session.openOdb(name=odb_path, readOnly=True)
vp  = session.viewports.values()[0]
vp.setValues(displayedObject=odb)

# resize the viewport so the export resolution comes out roughly square
vp.restore()
vp.setValues(width=240.0, height=180.0)

# --- common display style -------------------------------------------------
vp.odbDisplay.display.setValues(plotState=(CONTOURS_ON_DEF,))
from abaqusConstants import EXTERIOR, ALL
vp.odbDisplay.commonOptions.setValues(visibleEdges=EXTERIOR,
                                      edgeColorFillShade='Grey60',
                                      edgeLineThickness=VERY_THIN)

# choose the last frame of the only step
step = odb.steps.values()[-1]
last_frame = len(step.frames) - 1
vp.odbDisplay.setFrame(step=0, frame=last_frame)

# select S11 as the contour variable
vp.odbDisplay.setPrimaryVariable(
    variableLabel='S',
    outputPosition=INTEGRATION_POINT,
    refinement=(COMPONENT, 'S11'),
)

# --- contour appearance ---------------------------------------------------
vp.odbDisplay.contourOptions.setValues(
    contourType=BANDED,
    contourStyle=CONTINUOUS,
    numIntervals=12,
    spectrum='Rainbow',
)

# --- legend / colour bar --------------------------------------------------
vp.viewportAnnotationOptions.setValues(
    legend=ON, legendBox=OFF, legendPosition=(2, 98),
    title=OFF, titleBox=OFF,
    state=OFF, triad=ON,
    compass=OFF,
)
# strip the system-information block at the bottom of the canvas
session.printOptions.setValues(reduceColors=False,
                               vpDecorations=OFF,
                               vpBackground=OFF,
                               compass=OFF)
vp.viewportAnnotationOptions.setValues(
    legendNumberFormat=FIXED,
    legendDecimalPlaces=0,
    legendFont='-*-verdana-medium-r-normal-*-*-100-*-*-p-*-*-*',
    titleFont='-*-verdana-medium-r-normal-*-*-100-*-*-p-*-*-*',
)

# --- view orientation: show three faces of the block ---------------------
vp.view.setProjection(projection=PARALLEL)
vp.view.setValues(session.views['Iso'])
vp.view.fitView()
# nudge a bit so the colour bar does not overlap the geometry
vp.view.zoom(zoomFactor=0.85, mode=ABSOLUTE)

# --- exported PNG ---------------------------------------------------------
session.pngOptions.setValues(imageSize=(2400, 1600))
session.printToFile(
    fileName=out_stem,
    format=PNG,
    canvasObjects=(vp,),
)
print('wrote', out_stem + '.png')
odb.close()
