import os
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import findfont,FontProperties
BASE=Path(__file__).resolve().parent
HOME=BASE/'Rendered'
FON='Times New Roman'
INK='#183449';GREY='#536A77';SKY='#006BA6';GRN='#007D70';ORG='#C3520E'
VIO='#7D509B';GOLD='#986605';ICE='#D9E4EB';PALE='#EAF2F6';WARM='#FDF0E5';MINT='#E4F3EF';PURPLE='#F2EBF7'
LIGHT='#98AEBB';WHITE='white'
CURVE=1.28;AUX=1.03;LREF=.84;FRAME=.63;GRID=.38;SYM=4.5
SIZE=9.5;LABEL=10.;TICK=9.;LEG=9.;PANEL=11.5
W=190*72/25.4
def setup(root):
    global HOME
    HOME=Path(root).resolve()
    os.environ.setdefault('SOURCE_DATE_EPOCH','1767225600')

    findfont(FontProperties(family=FON),fallback_to_default=False)
    mpl.rcParams.update({'font.family':FON,'font.size':SIZE,'mathtext.fontset':'custom',
        'mathtext.rm':FON,'mathtext.it':FON+':italic','mathtext.bf':FON+':bold','mathtext.sf':FON,'mathtext.tt':FON,
        'mathtext.cal':FON+':italic','text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':GREY,
        'axes.linewidth':FRAME,'axes.labelsize':LABEL,'axes.labelpad':3.,'axes.axisbelow':True,
        'axes.spines.top':False,'axes.spines.right':False,'axes.xmargin':.035,'axes.ymargin':.06,
        'axes.formatter.useoffset':False,'axes.unicode_minus':True,'xtick.color':INK,'ytick.color':INK,
        'xtick.labelsize':TICK,'ytick.labelsize':TICK,'xtick.major.size':3.0,'ytick.major.size':3.0,
        'xtick.major.width':.60,'ytick.major.width':.60,'xtick.major.pad':2.4,'ytick.major.pad':2.4,
        'xtick.minor.size':1.7,'ytick.minor.size':1.7,'xtick.minor.width':.4,'ytick.minor.width':.4,
        'legend.fontsize':LEG,'legend.frameon':False,'legend.handlelength':1.75,'legend.handletextpad':.48,
        'legend.borderaxespad':.45,'legend.borderpad':.16,'legend.labelspacing':.30,'legend.columnspacing':1.0,
        'grid.color':ICE,'grid.linewidth':GRID,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
        'svg.hashsalt':'three-blade-response','path.simplify':False,'path.snap':False,'figure.dpi':144,
        'figure.facecolor':'white','axes.facecolor':'white','savefig.facecolor':'white','savefig.transparent':False,
        'lines.solid_capstyle':'round','lines.dash_capstyle':'butt','lines.dash_joinstyle':'round',
        'lines.linewidth':CURVE,'lines.markersize':SYM,'lines.markeredgewidth':.88,'scatter.edgecolors':'face',
        'figure.max_open_warning':0})
