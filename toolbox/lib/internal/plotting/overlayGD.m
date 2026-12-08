%%% GD Plotting on Delay Scans
function gdph = overlayGD(optSim,axh)
	arguments
		optSim	OpticalSim
		axh = optSim.FinalPlotter.SpectralEvoAxes(2);
	end
	GD  = optSim.System.GroupDelay;
	GD_um = -GD.*c.*1e6;	% Transform delay into length and invert to offset against tuning
	lamnm = optSim.SimWin.Lambdanm;

	hold(axh,"on")
	gdph = plot(axh,lamnm,GD_um,'w--',LineWidth=1);
	hold(axh,"off")
end