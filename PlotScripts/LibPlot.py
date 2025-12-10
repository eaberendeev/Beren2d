
import numpy as np

import matplotlib.pyplot as plt
from matplotlib import cm
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.colors as col
import matplotlib.ticker as ticker
from mpl_toolkits.axes_grid1 import make_axes_locatable
from matplotlib import gridspec
from matplotlib import rc
import struct
#f = open('rotJz', 'rb')

from ReadDataLib import *

#опеределенеи цветовых гамм
#для полей
cdict = {'red':	    ((0.0, 0.0, 0),
					 (0.35, 0.5859375, 0.5859375),
					 (0.4, 0, 0),#blue
					 (0.45, 0, 0),#0096ff
					 (0.495, 1, 1),#white
					 (0.505, 1, 1),#white
					 (0.55, 1, 1),#ff9600
					 (0.65, 1, 1),
                     (1.0, 0.5859375, 0.5859375)),
         'green':   ((0.0, 0.0, 0.0),
         		     (0.35, 0, 0),
         		     (0.4, 0, 0),#blue
         		     (0.45, 0.5859375, 0.5859375),#0096ff
         		     (0.495, 1, 1),#white
					 (0.505, 1, 1),#white
         		     (0.55, 0.5859375, 0.5859375),#ff9600
         		     (0.65, 0, 0),
                     (1.0, 0, 0)),
         'blue':    ((0.0, 0.5859375, 0.5859375),
                     (0.35, 1, 1),
                     (0.4, 1, 1),#blue
                     (0.45, 1, 1),#0096ff
                     (0.495, 1, 1),#white
					 (0.505, 1, 1),#white
                     (0.55, 0, 0),#ff9600
                     (0.65, 0.5859375, 0.5859375),
                     (1.0, 0, 0))}
#фазовая
phasecdict = {'red':(
(0.0, 1, 1),#white
(0.15, 0, 0),#0096ff
(0.35, 0, 0),#blue
(0.55, 1, 1),#ff9600
(0.75, 1, 1),
(1.0, 0.5859375, 0.5859375)),

'green':   (
(0.0, 1, 1),#white
(0.15, 0.5859375, 0.5859375),#0096ff
(0.35, 0, 0),#blue
(0.55, 0.5859375, 0.5859375),#ff9600
(0.75, 0, 0),
(1.0, 0, 0)),

'blue':    (
(0.0, 1, 1),#white
(0.15, 1, 1),#0096ff
(0.35, 1, 1),#blue
(0.55, 0, 0),#ff9600
(0.75, 0.5859375, 0.5859375),
(1.0, 0, 0))}

phasecdict1 = {'red':(
(0.0, 1, 1),#white
(0.25, 0, 0),#0096ff
(0.5, 0, 0),#blue
(0.6, 0, 0),#blue
(0.75, 1, 1),#ff9600
#(0.75, 1, 1),
(1.0, 0.5859375, 0.5859375)),

'green':   (
(0.0, 1, 1),#white
(0.25, 0.5859375, 0.5859375),#0096ff
(0.5, 0, 0),#blue
(0.6, 1, 1),#blue
(0.75, 0.5859375, 0.5859375),#ff9600
(0.75, 0.5859375, 0.5859375),#ff9600
#(0.75, 0, 0),
(1.0, 0, 0)),

'blue':    (
(0.0, 1, 1),#white
(0.25, 1, 1),#0096ff
(0.5, 1, 1),#blue
(0.6, 154./255, 154./255),#blue
(0.75, 0, 0),#ff9600
(0.75, 0, 0),#ff9600
#(0.75, 0.5859375, 0.5859375),
(1.0, 0, 0))}

densdict = {'red':(
(0.0, 0, 0),#black
(0.05, 156./205, 156./205),#grey
(0.15, 1, 1),#white
(0.3, 160./255, 160./255),
(0.4, 0./255, 0./255),
(0.5, 102/255, 102./255),
(0.65, 255/255, 255./255),
(1.0, 1, 1)),

'green':   (
(0.0, 0, 0),#white
(0.05, 156/205., 156/205.),#grey
(0.15, 1, 1),#white
(0.3, 32./255, 32./255),
(0.4, 0./255,0./255),
(0.5, 205./255, 205./255),
(0.65, 255./255, 255./255),
(1.0, 0, 0)),

'blue':    (
(0.0, 0, 0),#white
(0.05, 156/205., 156/205.),#grey
(0.15, 1, 1),#white
(0.3, 240./255, 240./255),
(0.4, 255./255, 255./255),
(0.5, 170./255, 170./255),
(0.65, 0./255, 0./255),
(1.0, 0, 0))}

def Plot1Ddens(DensData,Sort,Direction,Vmin,Vmax,title,SystemParameters,ax,fig):
	#Direction - 'long' или 'trans'
	#Coord - координата на которой делать срез Игрик для long и Икс для trans
	#if(Direction=='long'):
	#	Data1D=DensData[Sort][:][Coord]
	#	ax.set_xlim(int(SystemParameters['X_DampCellsLeft']), int(SystemParameters['Nx'])-int(SystemParameters['X_DampCellsRight']))
	#if(Direction=='trans'):#похоже что не работает
	#	print('!!',Direction)
	Coord=int(SystemParameters['NumCellsX'])
	#Data1D=DensData[Sort].np.swapaxes(Dens[PartSort],0,1)
	Data2D=np.swapaxes(DensData[Sort],0,1)
#	Data2D=DensData[Sort]
	Data1D=Data2D[:][Coord//2+2]


#        Dens[PartSort]=data.reshape(( Nr, Nz))

	#	ax.set_xlim(0, int(SystemParameters['Ny']))
	xlist = np.arange(0,int(SystemParameters['NumCellsY']))
	ylist = [Data1D[x] for x in xlist]
#       print(ylist)
	ax.plot(xlist,ylist, color="g",linestyle=':',lw=2.4, zorder=4)
	Data1D=Data2D[:][Coord//2-2]


#        Dens[PartSort]=data.reshape(( Nr, Nz))

	#	ax.set_xlim(0, int(SystemParameters['Ny']))
	xlist = np.arange(0,int(SystemParameters['NumCellsY']))
	ylist = [Data1D[x] for x in xlist]
#       print(ylist)
	ax.plot(xlist,ylist, color="r",linestyle=':',lw=2.4, zorder=4)
	Data1D=Data2D[:][2*Coord//3]


#        Dens[PartSort]=data.reshape(( Nr, Nz))

	#	ax.set_xlim(0, int(SystemParameters['Ny']))
	xlist = np.arange(0,int(SystemParameters['NumCellsY']))
	ylist = [Data1D[x] for x in xlist]
#       print(ylist)
	ax.plot(xlist,ylist, color="b",linestyle=':',lw=2.4, zorder=4)

	#ax.plot(Data1D, color="g")
	#ax.set_xlim(0,50)
	ax.set_ylim(0,Vmax)
	ax.tick_params(axis='y', colors="g")
	ax.set_xlabel('$x$')
	#ax.set_ylabel('dens, r = '+str(Coord*0.025), color="g")
	ax.yaxis.grid() # horizontal lines

	return 0

def Plot1Dfields(FieldData,Type,axes,Vmin,Vmax,title,SystemParameters,ax,fig):
	#x = np.arange(SystemParameters['Nx'])*float(SystemParameters['Cell_Dx'][0])
	#y = np.arange(SystemParameters['Ny'])*float(SystemParameters['Cell_Dx'][0])
	#X, Y = np.meshgrid(x,y)
	#print(X,Y)
	sizeX = int(SystemParameters['NumCellsX'])*float(SystemParameters['Dx'])
	sizeY = int(SystemParameters['NumCellsY'])*float(SystemParameters['Dy'])
	dampSizeX = int(SystemParameters['DampCellsX'])*float(SystemParameters['Dx'])

	#Coord=FieldData[Type].shape[0]//2
	if axes == "x":
		Data2D =  FieldData[Type]
	else:
		Data2D =  np.swapaxes(FieldData[Type],0,1)	
	Coord = Data2D.shape[0]//2
	Data1D=Data2D[:][Coord]
	ax.plot(Data1D, color="g",lw=1.4,label=Type)
	#ax.set_ylim(Vmin,Vmax)
	ax.yaxis.grid()
	#cm = col.LinearSegmentedColormap('fields',cdict,N=1024,gamma=1)
#	im=ax.imshow(FieldData[Type], vmin=Vmin, vmax=Vmax, cmap=cm,origin='lower',aspect='auto',extent=[0,72,0,64])
	#im=ax.imshow(FieldData[Type], vmin=Vmin, vmax=Vmax, cmap=cm,origin='lower',extent=[-dampSizeX,sizeX-dampSizeX,0,sizeY],aspect='auto')
	#ax.xaxis.set_ticks(x)
	#ax.yaxis.set_ticks(y)
	#locator=ticker.MaxNLocator(prune=None, nbins=5)
	#ax.yaxis.set_major_locator(locator)
	#locator=ticker.MaxNLocator(prune=None, nbins=5)
	#ax.xaxis.set_major_locator(locator)
	#ax.set_title(title)
#	ax.set_ylim(-1,25)
	#ax.set_xlim(0,sizeZ-2*dampSizeZ)
	ax.set_xlabel('$'+axes+'$')
	#ax.set_ylabel('$y$')
	ax.set_title(title)
	#ax.set_xlim(int(SystemParameters['X_DampCellsLeft'][0]), int(SystemParameters['Nx'][0])-int(SystemParameters['X_DampCellsRight'][0]))
	#ax.set_xlim(int(SystemParameters['Z_DampCellsLeft'][0]), int(SystemParameters['Nz'][0])-int(SystemParameters['Z_DampCellsRight'][0]))
	#ax.set_ylim(-10, int(SystemParameters['Nr'][0])-300)
	#divider = make_axes_locatable(ax)
	#cax = divider.append_axes("bottom", size="8%", pad=0.6)#свойства colorbar'а
	#cbar =fig.colorbar(im, cax=cax, orientation='horizontal')
	#tick_locator = ticker.MaxNLocator(nbins=3)
	#cbar.locator = tick_locator
		#cb = fig.colorbar(im,cax=cax, orientation='horizontal')#,ticks=[-1e-6,-0.5e-6,0,0.5e-6,1e-6]
	#cbar = fig.colorbar(cax, ticks=[-1, 0, 1], orientation='horizontal')
	#cbar.ax.set_xticklabels(['Low', 'Medium', 'High'])  # horizontal colorbar
	#cb = ax.colorbar(im,cax=cax, orientation='horizontal')#,ticks=[-1e-6,-0.5e-6,0,0.5e-6,1e-6]
	#cb.outline.set_linewidth(0.2)#ширина border'а у colorbar'а
	#cbar.formatter.set_powerlimits((0, 0))
	#cb.format=ticker.FuncFormatter(fmt)	
	#cbar.ax.xaxis.set_ticks_position('bottom')
	#cbar.update_ticks()

def Plot1DField(FieldData,Type,Coord,Vmin,Vmax,title,SystemParameters,ax,fig):
	#Direction - 'long' или 'trans'
	#Coord - координата на которой делать срез Игрик для long и Икс для trans
	Data1D=FieldData[Type][:][Coord]
	ax.set_xlim(int(SystemParameters['X_DampCellsLeft']), int(SystemParameters['Nx'])-int(SystemParameters['X_DampCellsRight']))
	ax.plot(Data1D, color="C0",lw=0.4,label=Type)
	ax.set_ylim(Vmin,Vmax)
	ax.yaxis.grid() # horizontal lines

	#ax.set_ylabel(Type,color="C0")
	ax.yaxis.tick_right()
	ax.tick_params(
			axis='x',          # changes apply to the x-axis
			which='both',      # both major and minor ticks are affected
			bottom='off',      # ticks along the bottom edge are off
			top='off',         # ticks along the top edge are off
			labelbottom='off') # labels along the bottom edge are off
	ax.yaxis.set_label_position('right')
	ax.tick_params(axis='y', colors="C0")
	ax.legend()
	return 0


def Plot2Ddens(DensData,Sort,Vmin,Vmax,title,SystemParameters,ax,fig):
	cm = col.LinearSegmentedColormap('phase',densdict,N=1024,gamma=1)
	sizeX = int(SystemParameters['NumCellsX'])*float(SystemParameters['Dx'])
	sizeY = int(SystemParameters['NumCellsY'])*float(SystemParameters['Dy'])
	dampSizeX = int(SystemParameters['DampCellsX'])*float(SystemParameters['Dx'])
	
	#flukacolors = [(1.0, 1.0, 1.0), (0.9, 0.6, 0.9), (1.0, 0.4, 1.0), (0.9, 0.0, 1.0), (0.7, 0.0, 1.0), (0.5, 0.0, 0.8), (0.0, 0.0, 0.8),
   #            (0.0, 0.0, 1.0), (0.0, 0.6, 1.0), (0.0, 0.8, 1.0), (0.0, 0.7, 0.5), (0.0, 0.9, 0.2), (0.5, 1.0, 0.0), (0.8, 1.0, 0.0),
   #            (1.0, 1.0, 0.0), (1.0, 0.8, 0.0), (1.0, 0.5, 0.0), (1.0, 0.0, 0.0), (0.8, 0.0, 0.0), (0.6, 0.0, 0.0), (0.0, 0.0, 0.0)]
	#cmap_name = 'fluka'
	#cm = col.LinearSegmentedColormap.from_list(cmap_name, flukacolors, N=300)

	im=ax.imshow(DensData[Sort], vmin=Vmin, vmax=Vmax, cmap=cm,origin='lower',extent=[-dampSizeX,sizeX-dampSizeX,0,sizeY],aspect='auto')
#	im=ax.imshow(DensData[Sort], vmin=Vmin, vmax=Vmax, cmap='Greys',origin='lower',aspect='auto')
	ax.set_xlabel('$x$')
	ax.set_ylabel('$y$')
	ax.set_title(title)
	divider = make_axes_locatable(ax)
	cax = divider.append_axes("bottom", size="8%", pad=0.6)#свойства colorbar'а
	cbar =fig.colorbar(im, cax=cax, orientation='horizontal')
	#ax.set_xlim(int(SystemParameters['Z_DampCellsLeft'][0]), int(SystemParameters['Nz'][0])-int(SystemParameters['Z_DampCellsRight'][0]))
#	ax.set_ylim(-1,25)
	#ax.set_xlim(0,sizeZ-2*dampSizeZ)
	xlist = np.arange(0,200,0.1)
	ylist = [6.7 for x in xlist]
#	print(ylist)
#	ax.plot(xlist,ylist, color="g",linestyle=':',lw=2.4, zorder=4)
	tick_locator = ticker.MaxNLocator(nbins=5)
	cbar.locator = tick_locator
	cbar.formatter.set_powerlimits((0, 0))
	locator=ticker.MaxNLocator(prune=None, nbins=5)
	cbar.ax.xaxis.set_ticks_position('bottom')
	ax.yaxis.set_major_locator(locator)
	locator=ticker.MaxNLocator(prune=None, nbins=5)
	ax.xaxis.set_major_locator(locator)
	cbar.update_ticks()

def Plot2DPhase(DensData,Sort,Vmin,Vmax,title,SystemParameters,ax,fig):
	cm = col.LinearSegmentedColormap('phase',densdict,N=1024,gamma=1)
	sizeX = int(SystemParameters['NumCellsX'])*float(SystemParameters['Dx'])
	sizeY = int(SystemParameters['NumCellsY'])*float(SystemParameters['Dy'])
	dampSizeX = int(SystemParameters['DampCellsX'])*float(SystemParameters['Dx'])
	im=ax.imshow(DensData[Sort], cmap=cm,origin='lower',extent=[-dampSizeX,sizeX-dampSizeX,0,sizeY],aspect='auto')
#	im=ax.imshow(DensData[Sort], vmin=Vmin, vmax=Vmax, cmap='Greys',origin='lower',aspect='auto')
	ax.set_xlabel('$x$')
	ax.set_ylabel('$p$')
	ax.set_title(title)
	divider = make_axes_locatable(ax)
	cax = divider.append_axes("bottom", size="8%", pad=0.6)#свойства colorbar'а
	cbar =fig.colorbar(im, cax=cax, orientation='horizontal')
	#ax.set_xlim(int(SystemParameters['Z_DampCellsLeft'][0]), int(SystemParameters['Nz'][0])-int(SystemParameters['Z_DampCellsRight'][0]))
#	ax.set_ylim(-1,25)
	#ax.set_xlim(0,sizeZ-2*dampSizeZ)
	xlist = np.arange(0,200,0.1)
	ylist = [6.7 for x in xlist]
#	print(ylist)
#	ax.plot(xlist,ylist, color="g",linestyle=':',lw=2.4, zorder=4)
	tick_locator = ticker.MaxNLocator(nbins=5)
	cbar.locator = tick_locator
	cbar.formatter.set_powerlimits((0, 0))
	locator=ticker.MaxNLocator(prune=None, nbins=5)
	cbar.ax.xaxis.set_ticks_position('bottom')
	ax.yaxis.set_major_locator(locator)
	locator=ticker.MaxNLocator(prune=None, nbins=5)
	ax.xaxis.set_major_locator(locator)
	cbar.update_ticks()
	
	
def Plot2Dphase(PhaseData,Sort,MomType,Vmin,Vmax,title,SystemParameters,ax,fig):
	cm = col.LinearSegmentedColormap('phase',phasecdict,N=1024,gamma=1)
#	im=ax.imshow(PhaseData[Sort][MomType], vmin=2*int(SystemParameters['PartNumPerCell'][0]), vmax=Vmax, cmap=cm,origin='lower',aspect='auto')
	im=ax.imshow(PhaseData[Sort][MomType], cmap=cm,origin='lower',aspect='auto')
	ax.set_xlabel('$x$')
	#y=[0,int(SystemParameters['PhaseDiagNum'][0])]
	if(MomType=='vz'):
		ax.set_ylabel('$v_x$')
		labels = [SystemParameters['Particles'][Sort]['PhaseMinX_Y'][0], SystemParameters['Particles'][Sort]['PhaseMaxX_Y'][0]]
		if(float(SystemParameters['Particles'][Sort]['PhaseMinX_Y'][0])<0):
			dv=(float(SystemParameters['Particles'][Sort]['PhaseMaxX_Y'][0])-float(SystemParameters['Particles'][Sort]['PhaseMinX_Y'][0]))/float(SystemParameters['PhaseDiagNum'][0])
			labels.append('0')
			y.append(-float(SystemParameters['Particles'][Sort]['PhaseMinX_Y'][0])/dv)
		if(Sort[-4:]=='BEAM'):
			vb=float(SystemParameters['Particles'][Sort]['Velocity'][0])
			dv=(float(SystemParameters['Particles'][Sort]['PhaseMaxX_Y'][0])-float(SystemParameters['Particles'][Sort]['PhaseMinX_Y'][0]))/float(SystemParameters['PhaseDiagNum'][0])
			vby=vb/dv-float(SystemParameters['Particles'][Sort]['PhaseMinX_Y'][0])/dv
			#print('!!!',vb,dv,vby)
			labels.append(str(round(vb,2)))
			y.append(vby)
			#x1, y1 = [0, int((SystemParameters['PhaseDiagNum'][0]))], [vby, vby]
			#plt.plot(x1, y1, '--')
	if(MomType=='vy'):
		ax.set_ylabel('$v_y$')
		labels = [SystemParameters['Particles'][Sort]['PhaseMinX_Y'][1], SystemParameters['Particles'][Sort]['PhaseMaxX_Y'][1]]

		if(float(SystemParameters['Particles'][Sort]['PhaseMinX_Y'][1])<0):
			dv=(float(SystemParameters['Particles'][Sort]['PhaseMaxX_Y'][1])-float(SystemParameters['Particles'][Sort]['PhaseMinX_Y'][1]))/float(SystemParameters['PhaseDiagNum'][0])
			labels.append('0')
			y.append(-float(SystemParameters['Particles'][Sort]['PhaseMinX_Y'][1])/dv)
	
	#plt.yticks(y, labels)
	ax.yaxis.grid() # horizontal lines
	#coordConvert=float(SystemParameters['PhaseDiagCoordNum'][0])/SystemParameters['Nx']
	#ax.set_xlim(float(SystemParameters['X_DampCellsLeft'][0])*coordConvert, float(SystemParameters['PhaseDiagCoordNum'][0])-float(SystemParameters['X_DampCellsRight'][0])*coordConvert)
	divider = make_axes_locatable(ax)
	ax.set_ylim(0, 4)
	cax = divider.append_axes("bottom", size="2%", pad=0.6)#свойства colorbar'а
	cbar =fig.colorbar(im, cax=cax, orientation='horizontal')
	#ax.set_xlim(int(SystemParameters['X_DampCellsLeft'][0]), int(SystemParameters['Nx'])-int(SystemParameters['X_DampCellsRight'][0]))
	#ax.set_ylim(int(SystemParameters['Y_DampCellsBottom'][0]), int(SystemParameters['Ny'])-int(SystemParameters['Y_DampCellsTop'][0]))
	tick_locator = ticker.MaxNLocator(nbins=5)
	cbar.locator = tick_locator
	cbar.formatter.set_powerlimits((0, 0))
	cbar.ax.xaxis.set_ticks_position('bottom')
	cbar.update_ticks()
	
def Plot2Dfields(FieldData,Type,Vmin,Vmax,title,SystemParameters,ax,fig):
	#x = np.arange(SystemParameters['Nx'])*float(SystemParameters['Cell_Dx'][0])
	#y = np.arange(SystemParameters['Ny'])*float(SystemParameters['Cell_Dx'][0])
	#X, Y = np.meshgrid(x,y)
	#print(X,Y)
	sizeX = int(SystemParameters['NumCellsX'])*float(SystemParameters['Dx'])
	sizeY = int(SystemParameters['NumCellsY'])*float(SystemParameters['Dy'])
	dampSizeX = int(SystemParameters['DampCellsX'])*float(SystemParameters['Dx'])
	cm = col.LinearSegmentedColormap('fields',cdict,N=1024,gamma=1)
#	im=ax.imshow(FieldData[Type], vmin=Vmin, vmax=Vmax, cmap=cm,origin='lower',aspect='auto',extent=[0,72,0,64])
	im=ax.imshow(FieldData[Type], vmin=Vmin, vmax=Vmax, cmap=cm,origin='lower',extent=[-dampSizeX,sizeX-dampSizeX,0,sizeY],aspect='auto')
	#ax.xaxis.set_ticks(x)
	#ax.yaxis.set_ticks(y)
	locator=ticker.MaxNLocator(prune=None, nbins=5)
	ax.yaxis.set_major_locator(locator)
	locator=ticker.MaxNLocator(prune=None, nbins=5)
	ax.xaxis.set_major_locator(locator)
	#ax.set_title(title)
#	ax.set_ylim(-1,25)
	#ax.set_xlim(0,sizeZ-2*dampSizeZ)
	ax.set_xlabel('$x$')
	ax.set_ylabel('$y$')
	ax.set_title(title)
	#ax.set_xlim(int(SystemParameters['X_DampCellsLeft'][0]), int(SystemParameters['Nx'][0])-int(SystemParameters['X_DampCellsRight'][0]))
	#ax.set_xlim(int(SystemParameters['Z_DampCellsLeft'][0]), int(SystemParameters['Nz'][0])-int(SystemParameters['Z_DampCellsRight'][0]))
	#ax.set_ylim(-10, int(SystemParameters['Nr'][0])-300)
	divider = make_axes_locatable(ax)
	cax = divider.append_axes("bottom", size="8%", pad=0.6)#свойства colorbar'а
	cbar =fig.colorbar(im, cax=cax, orientation='horizontal')
	tick_locator = ticker.MaxNLocator(nbins=3)
	cbar.locator = tick_locator
		#cb = fig.colorbar(im,cax=cax, orientation='horizontal')#,ticks=[-1e-6,-0.5e-6,0,0.5e-6,1e-6]
	#cbar = fig.colorbar(cax, ticks=[-1, 0, 1], orientation='horizontal')
	#cbar.ax.set_xticklabels(['Low', 'Medium', 'High'])  # horizontal colorbar
	#cb = ax.colorbar(im,cax=cax, orientation='horizontal')#,ticks=[-1e-6,-0.5e-6,0,0.5e-6,1e-6]
	#cb.outline.set_linewidth(0.2)#ширина border'а у colorbar'а
	cbar.formatter.set_powerlimits((0, 0))
	#cb.format=ticker.FuncFormatter(fmt)	
	cbar.ax.xaxis.set_ticks_position('bottom')
	cbar.update_ticks()


def PlotIntegMPI(IntegEnergy,SystemParameters,ax):
	time=np.arange(0,len(IntegEnergy['AllFields']))*float(SystemParameters['dt'][0])
	ax.plot(time,IntegEnergy['AllFields']+IntegEnergy['0']['IONS_Chg']+IntegEnergy['1']['ELECTRONS_Chg']+IntegEnergy['2']['LEFTBEAM_Chg'],label=SystemParameters['FolderName'][0])
	ax.set_xlabel('$t/\omega_p$')

