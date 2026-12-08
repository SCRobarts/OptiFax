%%% Spectrogram Plotter
function [ph,pSpec,olphs] = plotspectrogram(tfs,lnm,pSpec,wavlims,cax,freqScale,olphs,diff_flag)
	arguments
		tfs 
		lnm 
		pSpec 
		wavlims 
		cax = [];
		freqScale = 0;
		olphs = [];
		diff_flag = 0;
	end
	
	lID = and(lnm>wavlims(1),lnm<wavlims(2));
	lnm = lnm(lID);
	pSpec = pSpec(lID,:);
	
	pMax = round(max(pSpec,[],'all')+1);
	% pMin = max(pMax-35,min(pSpec,[],'all'));
	pMin = min(pSpec,[],'all');
	
	if isempty(cax)
		cax = axes;
	end
	if isempty(cax.Children)
		if freqScale
			fTHz = (c./lnm).*1e-3;
			flims = [min(fTHz),max(fTHz)];
			lum = lnm.*1e-3;
	
			tlh = cax.Parent;
			tln = cax.Layout.Tile;
			tlspan = cax.Layout.TileSpan;
	
			pcolour(tfs,lum,pSpec,cax,1,0);
			ytickformat(cax,"%.2f");
			yts_lam = cax.YTick;
			ytls_lam = cax.YTickLabel';
			yts_nu = (c./fliplr(yts_lam)).*1e-6;
	
			ph = pcolour(tfs,fTHz,pSpec,cax,1,0);
			cax.YDir = "reverse";
			cax.YAxisLocation = "right";
	
			lamax = axes(tlh);
			lamax.Layout.Tile = tln;
			lamax.Layout.TileSpan = tlspan;
			ylim(lamax,flims)
			yticks(lamax,yts_nu)
			yticklabels(lamax,fliplr(ytls_lam))
			lamax.YDir = "reverse";
			lamax.Color = 'none';
			lamax.XTick = [];
			ylabel(lamax,"Wavelength / \mum")
			title(lamax,"Lambda Spectrogram","Visible",0);
			% axes(cax);
			[olphs,olaxhs]= olspectrogram(cax,fTHz,tfs,pSpec,olphs,diff_flag);
			ylim(olaxhs(2),flims);
			olaxhs(2).YDir = "reverse";
		else
			ph = pcolour(tfs,lnm,pSpec,cax,1,0);
			ylabel(cax,"Wavelength / nm")
			[olphs,olaxhs] = olspectrogram(cax,lnm,tfs,pSpec,olphs,diff_flag);
		end
		xlim(cax,[min(tfs) max(tfs)])
		colormap hot
		shading interp
		clim(cax,[pMin pMax])
		xlabel(cax,"Time / fs")
		title(cax,"Pulse Spectrogram")
		colorbar(cax);

		xlim(olaxhs(1),[min(tfs) max(tfs)]);
	
	else
		ph = cax.Children;
		cax.Children.CData = pSpec;
		cax.CLim = [pMin pMax];
		olphs = olspectrogram([],[],[],pSpec,olphs,diff_flag);
	end

	
end