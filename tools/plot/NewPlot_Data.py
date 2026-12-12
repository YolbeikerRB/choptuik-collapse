from matplotlib     import cm
from Plot_Functions import *
import argparse
from pathlib import Path

#==============================================================================
global labelD

labelD = {  'sfield'  : r'$\phi(t,r)$',
			'fi'      : r'$\Phi(t,r)$',
			'pi'      : r'$\Pi(t,r)$',
			'aData'   : '$a(t,r)$',
			'alfa'    :  r'$\alpha(t,r)$',
			'mass'    : '$m_{MS}(t,r)$',
			'X'       : r'$X(t,r)$',
			'L'       : r'$\mathcal{L}(t,r)$',
			'LX'      : r'$\mathcal{L,}_{x}$',
			'LXX'     : r'$\mathcal{L,}_{xx}$',
			'grr'     : r'$g^{rr}$',
			'gtt'     : r'$g^{tt}$',
			'egrr'    : r'$\tilde{g}^{rr}$',
			'egtt'    : r'$\tilde{g}^{tt}$',
			'ricci'   : '$R$',
			'R2'      : r'$R_{\mu\nu} R^{\mu\nu}$',
			'csonido' : '$c_s^2$',
			'densityE': 'densityE',
			'NCC'     : r'$R_{\mu\nu}\, n^\mu n^\nu$',
			'hyperb'  : r'$\mathcal{L}_{x}+2X\mathcal{L}_{xx}$',
			'cond2'   : r'$\mathcal{L,}_{xx}/\mathcal{L}_{x}$ $( < 0 \to SuperL)$',
			'det_eg'  : r'$|\det(\tilde{g}^{\mu\nu})|$',
			'eigenP'  : r'$\lambda_+$',
			'eigenN'  : r'$\lambda_-$',
			'VP'      : r'$V_+$',
			'VN'      : r'$V_-$',
			'rho'     : r'$\rho(t,r)$',
			'P'       : r'$P(t,r)$',
			'omega'   : r'$\omega(t,r)$',
			'res_Gtr' : r'Res$[G_{tr}(t,r)]$'}

##==============================================================================
#------------------------------------------------------------------------------
def module_Plot_Funtion(ax, dFile, time, function, color='C0', opt=None):

	grid  = dFile['grid'][...]
	power = 1.0

	if '**' in function:
		power    = float(function[function.index('**')+2:])
		function = function[:function.index('**')]

	dataToPlot = globals()[f'{function}_'](dFile, time)
	nameOfPlot = labelD.get(function)

	if opt == 'dr':
		dataToPlot = FD1_2O(dataToPlot, grid[1]-grid[0])
		nameOfPlot = r'$\partial_r$'+nameOfPlot
	elif opt == 'x2':
		dataToPlot = dataToPlot**2
		nameOfPlot = nameOfPlot + r'$^2$'

	if power != 1.0:
		dataToPlot = dataToPlot**power
		nameOfPlot = nameOfPlot + rf'$^{int(power)}$'

	return ax.plot(grid, dataToPlot, color=color, label=nameOfPlot, lw=2.0)


#==============================================================================
#------------------------------------------------------------------------------
def module_3DPlot(ax, dFile, saltar, grafData, color=cm.coolwarm):

	labels    = list(dFile.keys())[:-2]
	Plot_time = labels[0::saltar]
	grid      = dFile['grid'][...]

	if Plot_time[-1] != labels[-1]:
		Plot_time.append(labels[-1])

	time, function = [], []

	for dat in Plot_time:
		time.append(float(dat))
		exec('function.append(' + grafData + '_(dFile, dat))')

	X, Y = np.meshgrid(time, grid)
	Z    = np.array(function).T

	ax.plot_surface(  X, Y, Z, alpha=0.3)
	ax.plot_wireframe(X, Y, Z, alpha=0.1, color='black')

	minZ = ax.get_zlim()[0]
	maxX = ax.get_xlim()[0]
	cset = ax.contourf(X, Y, Z, zdir='z', offset=minZ, cmap=color, alpha=0.5)
	cset = ax.contour( X, Y, Z, zdir='x', offset=maxX, cmap=color.reversed())


#==============================================================================
#------------------------------------------------------------------------------
def module_Plot_clines(ax, time_list, r_list_P, r_list_N, dt):

	r_list_1 = [r_list_P]
	r_list_2 = [r_list_N]
	time_lis = []

	for time in time_list:
		coe1 = clines_(r_list_1[-1], dFile, time, 'P')
		coe2 = clines_(r_list_2[-1], dFile, time, 'N')

		r_list_1.append(r_list_1[-1] + dt*coe1)
		r_list_2.append(r_list_2[-1] + dt*coe2)
		time_lis.append(float(time)*dt)

	r_list_1 = np.array(r_list_1).T
	r_list_2 = np.array(r_list_2).T

	for j in range(len(r_list_1)):
		ax.plot(r_list_1[j][:-1], time_lis, 'C0')
		ax.plot(r_list_2[j][:-1], time_lis, 'C1')


#==============================================================================
#------------------------------------------------------------------------------
def data_file_path(aco, po, points, family):
	return 'Data/hdf5/CC{0}_{1:.1f}d_{2:.3e}_{3:d}.hdf5'.format(
		family, aco, po, points)


def run_file_path(directory, aco, po, points, family, reference=None):
	directory = Path(directory)
	with (directory / 'metadata.txt').open() as source:
		metadata = dict(line.rstrip('\n').split('=', 1) for line in source)
	if (int(metadata['np']) != points or float(metadata['Dim']) != aco or
			float(metadata['po']) != po or metadata['family'] != family):
		raise ValueError(f'Parameters do not match metadata in {directory}')
	if reference is not None:
		for key in ('solver', 'binary_fnv1a64', 'tsave'):
			if metadata[key] != reference[key]:
				raise ValueError(f'{key} does not match the first run in {directory}')
	if metadata['save'] != 'T':
		raise ValueError(f'Run has no saved snapshots: {directory}')
	return directory / 'result.hdf5', metadata


#------------------------------------------------------------------------------
def main():
	parser = argparse.ArgumentParser(add_help=False)
	parser.add_argument('--run')
	parser.add_argument('--run2')
	parser.add_argument('--run4')
	options, remaining = parser.parse_known_args(sys.argv[1:])
	sys.argv = [sys.argv[0]] + remaining
	if not options.run and (options.run2 or options.run4):
		parser.error('--run2 and --run4 require --run')

	if len(sys.argv) < 2:
		parser.error('Missing plotting arguments; use ? for the existing help')
	if sys.argv[1] == '?':
		Info_of_the_code()
		exit()

	if sys.argv[1] == '-f':
		print_functions()
		exit()

	if len(sys.argv) <= 5:
		print('  ERROR: This program needs more parameters. Run\n\t$ PlotData ?\n  to see the available options')
		exit()

	###---------------		INFORMATION TO PLOT THE DATA		-----------###
	po      = float(sys.argv[1])			#	Amplitude of the Scalar Field
	NofData = int(sys.argv[2])				#	Number of points in the grid
	ACO     = float(sys.argv[3])			#	Coupling of the K-essence term
	family  = sys.argv[4]					#

	if '-t' in sys.argv:
		post     = sys.argv.index('-t')
		grafData = sys.argv[5:post]
		specData = sys.argv[post+1]

	else :
		specData = str(0)
		grafData = sys.argv[5:]

	if options.run and grafData[0] == 'Qtest' and not (options.run2 and options.run4):
		parser.error('Qtest with --run also requires --run2 and --run4')
	if (options.run2 or options.run4) and grafData[0] != 'Qtest':
		parser.error('--run2 and --run4 are only used by Qtest')
	try:
		if options.run:
			first_file, reference = run_file_path(options.run, ACO, po, NofData, family)
			if grafData[0] == 'Qtest':
				second_file, _ = run_file_path(options.run2, ACO, po, 2*NofData, family, reference)
				fourth_file, _ = run_file_path(options.run4, ACO, po, 4*NofData, family, reference)
		else:
			first_file = data_file_path(ACO, po, NofData, family)
			if grafData[0] == 'Qtest':
				second_file = data_file_path(ACO, po, 2*NofData, family)
				fourth_file = data_file_path(ACO, po, 4*NofData, family)
	except (OSError, ValueError, KeyError) as error:
		parser.error(str(error))

	saltar = 5
	if '-s' in sys.argv:
		saltar = int(sys.argv[sys.argv.index('-s') + 1])

	vel  = 20
	if '-v' in sys.argv:
		vel = float(sys.argv[sys.argv.index('-v') + 1])

	###---------------	READING THE FILE CONTAINING THE DATA	----------------###
	global dFile
	dFile  = h5py.File(first_file, 'r', libver='latest', swmr=True)
	labels = list(dFile.keys())[:-2]

	Tmax = len(labels)
	if '-tmax' in sys.argv:
		Tmax = int(sys.argv[sys.argv.index('-tmax') + 1])


	opt = None
	if grafData[0] == 'dr' or grafData[0] == 'x2':
		opt = grafData[0]
		grafData = grafData[1:]


	#===================================================================================
	if grafData[0] == 'clines':

		fig, ax = plt.subplots(1,1)

		Plot_time = labels[0::saltar]
		grid      = dFile['grid'][...]
		skip      = abs(int(specData))
		time_list = labels[0::saltar*2]

		dt2 = dFile['/' + time_list[2] + '/time'][...]
		dt1 = dFile['/' + time_list[1] + '/time'][...]
		dt  = abs(dt2 - dt1)

		#---	Plot lines inside the grid
		module_Plot_clines(ax, time_list, grid[::saltar], grid[::saltar], dt)

		#---	Plot lines outside the grid but continues in the grid
		for kk in range(1, len(time_list)):
			module_Plot_clines(ax, time_list[kk:], [grid[0]], [grid[-1]], dt)

		plt.title(r'$\phi_o = ' + '{0:.2e}'.format(po).replace('e', '[') + ']$', fontsize=16)
		plt.xlim(grid[0], grid[-1])
		plt.ylim(0, float(time_list[-1])*dt)
		plt.xlabel('$r$', fontsize=16)
		plt.ylabel('$t$', fontsize=16)

		plt.tight_layout()
		plt.show()


	#===================================================================================
	elif grafData[0] == 'Qtest':

		File2 = dFile
		File4 = h5py.File(second_file, 'r')
		File8 = h5py.File(fourth_file, 'r')

		l2 = list(File2.keys())[:-2]
		l4 = list(File4.keys())[:-2]
		l8 = list(File8.keys())[:-2]
		if options.run:
			for i, label in enumerate(l2):
				if 2*i >= len(l4) or 4*i >= len(l8):
					parser.error('Qtest runs do not have enough matching snapshots')
				times = [float(np.asarray(file[name + '/time'][...]).reshape(-1)[0])
				         for file, name in ((File2, label), (File4, l4[2*i]), (File8, l8[4*i]))]
				if not np.allclose(times, times[0], rtol=1e-12, atol=1e-14):
					parser.error('Qtest snapshot times do not match')
		time = np.float64(l2)

		for data in grafData[1:]:
			Q = []
			for i in range(len(l2)):
				num = File4[l4[2*i]+'/'+data][...][0::2]-File2[l2[1*i]+'/'+data][...]
				den = File8[l8[4*i]+'/'+data][...][0::4]-File4[l4[2*i]+'/'+data][...][0::2]
				num = norm_l2(num)
				den = norm_l2(den)
				if den != 0: Q.append(num/den/4.)

			kk = abs(len(Q) - len(time))
			plt.plot(time[kk:], Q, label=labelD.get(data))

		plt.xlabel('$t$', fontsize=16)
		plt.ylabel(r'$Q[\chi](t)$', fontsize=16)
		plt.legend(loc='best', fontsize=16, frameon=False)
		plt.title('Convergence Test')
		plt.tight_layout()
		plt.show()
		plt.close()


	#===================================================================================
	elif grafData[0] == 'check':

		if int(specData) < 0: timeToPlot = labels[int(specData)]
		else:                 timeToPlot = specData.zfill(len(labels[0]))

		grid = dFile['grid'][...]

		func = grr_(dFile, timeToPlot)
		if np.any(func<0): print('(x-) {0:20s}: It Collapses\tr = {1:f}'.format('grr condition', grid[func.argmin()]))
		else:              print('(v ) {0:20s}: It is negative\tmin = {1:f}'.format('grr condition', func.min()))

		func = gtt_(dFile, timeToPlot)
		if np.any(func>0): print('(x-) {0:20s}: It is positive\tr = {1:f}'.format('gtt condition', grid[func.argmax()]))
		else:              print('(v ) {0:20s}: It is negative\tmin = {1:f}'.format('gtt condition', func.max()))

		func = egrr_(dFile, timeToPlot)
		if np.any(func<0): print('(x-) {0:20s}: It Collapse\tr = {1:f}'.format('egrr condition', grid[func.argmin()]))
		else:              print('(v ) {0:20s}: It is not zero\tmax = {1:f}'.format('egrr condition', func.min()))

		func = egtt_(dFile, timeToPlot)
		if np.any(func>0): print('(x-) {0:20s}: It is positive\tr = {1:f}'.format('egtt condition', grid[func.argmax()]))
		else:              print('(v ) {0:20s}: It is negative\tmax = {1:f}'.format('egtt condition', func.max()))

		func = LX_(dFile, timeToPlot)
		if np.any(func<0): print('(x-) {0:20s}: It is negative\tr = {1:f}'.format('LX condition', grid[func.argmin()]))
		else:              print('(v ) {0:20s}: It is positive\tmin = {1:f}'.format('LX condition', func.min()))

		func = LXX_(dFile, timeToPlot)
		if np.any(func<0): print('(x-) {0:20s}: It is negative\tr = {1:f}'.format('LXX condition', grid[func.argmin()]))
		else:              print('(v ) {0:20s}: It is positive\tmin = {1:f}'.format('LXX condition', func.min()))

		func = NCC_(dFile, timeToPlot)
		if np.any(func<0): print('(x-) {0:20s}: It is negative\tr = {1:f}'.format('NCC condition', grid[func.argmin()]))
		else:              print('(v ) {0:20s}: It is positive\tmin = {1:f}'.format('NCC condition', func.min()))

		func = csonido_(dFile, timeToPlot)
		if np.any(func<0): print('(x-) {0:20s}: It is negative\tr = {1:f}'.format('c_sonido condition', grid[func.argmin()]))
		else:              print('(v ) {0:20s}: It is positive\tmin = {1:f}'.format('c_sonido condition', func.min()))

		func = det_eg_(dFile, timeToPlot)
		if np.any(func<=0): print('(x-) {0:20s}: It is negative\tr = {1:f}'.format('det_eg condition', grid[func.argmin()]))
		else:               print('(v ) {0:20s}: It is positive\tmin = {1:f}'.format('det_eg condition', func.min()))

		func = hyperb_(dFile, timeToPlot)
		if np.any(func<=0): print('(x-) {0:20s}: It is negative\tr = {1:f}'.format('hyperb condition', grid[func.argmin()]))
		else:               print('(v ) {0:20s}: It is positive\tmin = {1:f}'.format('hyperb condition', func.min()))

	#===================================================================================
	elif grafData[0] == 'l2_norm':

		for function in grafData[1:]:
			Data = []
			Time = []
			for time in labels:
				dataToPlot = globals()[f'{function}_'](dFile, time)
				norm = norm_l2(dataToPlot)
				Data.append(norm)
				Time.append(float(time))
			plt.plot(Time, Data, label=' $||$' + labelD.get(function) + '$||_2$')

		if len(grafData[1:]) == 1:
			plt.ylabel('$||$'+labelD.get(grafData[1])+'$||_2$', fontsize=16)
		else:
			plt.legend(loc='best', fontsize=16, frameon=False)

		plt.xlabel('$t$', fontsize=16)
		plt.tight_layout()
		plt.show()


	#===================================================================================
	elif grafData[0] != 'all' and specData == 'colored':
		'''
		This section produce a colormap plot (r vs. time) of the given function
		'''

		time_l = []
		Data   = []

		grid   = dFile['grid'][...]

		for tim in labels[::saltar]:
			timeP = dFile[tim + '/time'][...]
			data  = egrr_(dFile, tim)
			time_l.append(timeP)
			exec('Data.append(' + grafData[0] + '_(dFile, tim))')

		time_l = np.array(time_l)
		Data   = np.array(Data)

		X, Y = np.meshgrid(grid, time_l)

		plt.pcolormesh(X, Y, Data, cmap=cm.RdBu)
		plt.ylabel('$time$', fontsize=18)
		plt.xlabel('$r$'   , fontsize=18)
		plt.colorbar()
		plt.tight_layout()
		plt.show()


	#===================================================================================
	elif grafData[0] != 'all' and specData != 'all' and specData != 'all_time':

		if int(specData) < 0: timeToPlot = labels[int(specData)]
		else:                 timeToPlot = specData.zfill(len(labels[0]))

		fig1, ax = plt.subplots(1,1)

		for i, val in enumerate(grafData):
			module_Plot_Funtion(ax, dFile, timeToPlot, val, color=f'C{i}', opt=opt)

		if len(grafData) == 1:
			ax.set_ylabel(labelD.get(grafData[0]), fontsize=16)

		else:
			plt.legend(loc='best', fontsize=16, frameon=False)

		plt.title(rf'$t = {int(timeToPlot)}\Delta t$', fontsize=14)
		plt.xlabel('$r$', fontsize=16)
		plt.tight_layout()
		plt.show()


	#=======================================================================================
	elif grafData[0] != 'all' and specData == 'all':

		maxC   = 10

		fig1     = plt.figure(figsize=(7,6))
		PlotGrid = plt.GridSpec(1, maxC)

		ax1 = plt.subplot(PlotGrid[0,0:maxC-1])
		ax2 = plt.subplot(PlotGrid[0,  maxC-1])

		ax2.get_xaxis().set_ticks([])
		ax2.yaxis.tick_right()
		ims1 = []

		Plot_time = labels[0 : Tmax+1 : saltar]

		for dat in Plot_time:

			line = []
			for i in range(len(grafData)):
				data1, = module_Plot_Funtion(ax1, dFile, dat, grafData[i], color=f'C{i}', opt=opt)
				line.append(data1)

			time, = ax2.plot([0,1], [float(dat)]*2, 'r')
			line.append(time)
			ims1.append(line)

		x1 = animation.ArtistAnimation(fig1, ims1, interval=vel, blit=True)
		ax1.set_xlabel('$r$'   , fontsize=16)
		ax2.set_xlabel('$time$', fontsize=14)

		handles, labels = ax1.get_legend_handles_labels()

		if len(grafData) == 1: ax1.set_ylabel(labels[0], fontsize=16)
		else:
			by_label = dict(zip(labels[:len(grafData)], handles[:len(grafData)]))
			ax1.legend(by_label.values(), by_label.keys(), loc='upper right', frameon=False, fontsize=16)

		plt.tight_layout()
		plt.show()
		#x1.save('Simulation.mp4', writer=writer, dpi=600)


	#===================================================================================
	elif grafData[0] == 'all' and specData != 'all':

		if int(specData) < 0: timeToPlot = labels[int(specData)]
		else:                 timeToPlot = specData.zfill(len(labels[0]))

		data   = ['fi', 'pi', 'aData', 'alfa']
		nzeros = len(labels[0])

		fig1, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2,2, figsize=(7, 6))

		for i, ax in enumerate([ax1, ax2, ax3, ax4]):
			module_Plot_Funtion(ax, dFile, timeToPlot, data[i], opt=opt)

			ax.set_xlabel('$r$', fontsize=16)
			handles, labels = ax.get_legend_handles_labels()
			ax.set_ylabel(labels[0], fontsize=16)
			if i < len(data) - 2:  ax.tick_params(axis='x', direction = 'in')
			if i > 1: ax.set_xlabel('$r$', fontsize=16)

		plt.tight_layout()
		#plt.subplots_adjust(hspace=0)
		plt.show()


	#=======================================================================================
	elif grafData[0] == 'all' and specData == 'all':

		data = ['sfield', 'fi', 'pi', 'aData', 'alfa']
		scale = 2

		fig = plt.figure(figsize= (7,6) )
		PlotGrid = plt.GridSpec(3*scale+1, 2)
		ax1 = plt.subplot(PlotGrid[        :scale   ,:])
		ax2 = plt.subplot(PlotGrid[ scale  :2*scale ,0])
		ax3 = plt.subplot(PlotGrid[ scale  :2*scale ,1])
		ax4 = plt.subplot(PlotGrid[2*scale :3*scale ,0])
		ax5 = plt.subplot(PlotGrid[2*scale :3*scale ,1])
		ax6 = plt.subplot(PlotGrid[3*scale          ,:])
		ims1 = []

		for dat in labels[0:Tmax+1:saltar]:
			data1, = module_Plot_Funtion(ax1, dFile, dat, data[0], 'C1', opt=opt)
			data2, = module_Plot_Funtion(ax2, dFile, dat, data[1], 'C0', opt=opt)
			data3, = module_Plot_Funtion(ax3, dFile, dat, data[2], 'C0', opt=opt)
			data4, = module_Plot_Funtion(ax4, dFile, dat, data[3], 'C0', opt=opt)
			data5, = module_Plot_Funtion(ax5, dFile, dat, data[4], 'C0', opt=opt)
			data6, = ax6.plot([float(dat)]*2, [0,1], 'r')
			ims1.append([data1, data2, data3, data4, data5, data6])

		x1 = animation.ArtistAnimation(fig, ims1, interval=vel, blit=True)

		ind = 0
		for ax in [ax1, ax2, ax3, ax4, ax5]:
			handles, Labels = ax.get_legend_handles_labels()
			ax.set_ylabel(Labels[0], fontsize=15)
			ind += 1

		ax6.set_xlim(int(labels[0]), int(Tmax+1))
		ax6.set_ylabel('time')
		ax6.get_yaxis().set_ticks([])
		plt.tight_layout()
		plt.show()


	#===================================================================================
	elif grafData[0] != 'all' and specData == 'all_time':
		""" In this section we plot the minimum or maximum of the functions
			listed in 'grafData' for all times of the evolution
		"""

		Data      = []
		time_list = []

		for time in labels:
			data = []
			for func in grafData:
				exec('data.append(min(' + func + '_(dFile, time)))')

			Data.append(data)
			time_list.append(int(time))
		Data = np.array(Data).T

		fig1, ax = plt.subplots(1,1)
		for i in range(len(grafData)):
			plt.plot(time_list, Data[i], label=labelD.get(grafData[i]))

		if len(grafData) == 1:
			ax.set_ylabel(labelD.get(grafData[0]), fontsize=16)
		else:
			plt.legend(loc='best', fontsize=16, frameon=False)

		plt.xlabel('$r$', fontsize=16)
		plt.tight_layout()
		plt.show()


	dFile.close()


#=======================================================================================
#---------------------------------------------------------------------------------------
if __name__ == '__main__':

	import sys
	import h5py
	import numpy as np
	import matplotlib.pyplot as plt
	import matplotlib.animation as animation
	from mpl_toolkits.mplot3d import axes3d

	import matplotlib
	matplotlib.use('TKAgg')
	matplotlib.rc('text', usetex=True)
	matplotlib.rc('xtick', labelsize=14)
	matplotlib.rc('ytick', labelsize=14)

	main()
