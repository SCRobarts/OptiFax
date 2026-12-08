classdef OpticalPulse < matlab.mixin.Copyable
	%	Sebastian C. Robarts 2023 - sebrobarts@gmail.com
	properties
		Name = "Pulse";
		Source	Laser
		Duration
		Radius	= 35e-6;	% 1/e Intensity radius (m)
		SubPulse = 0;		% Whether to perform certain get operations on a specific subpulse index
		AppliedGDD = 0;
		GDDCorrection = 1;
		BeamScaling = 0;
		TemporalField		% E(t) / (V/m) complex array
		SimWin	SimWindow
	end
	properties (Transient)
		Medium	Optic = Optic("T","AR","air");
		Beam	GaussianBeam
	end
	properties (Dependent)
		AverageIntensity
		PeakIntensity
		Area
		Energy
		FrequencyFWHM
		WavelengthFWHM
		WavelengthFWTM	% Full-Width Tenth Maxium
		DurationTL		% Transform limited current pulse duration (I fwhm)
		DurationCheck	% Current pulse duration (I fwhm)
		CombinedPower	% Sum over annuli
		SpectralField
		SpectralPhase
		TemporalPhase
		TemporalFieldTL		% Transform limited version of TemporalField
		EnergySpectralDensity
		ESD_pJ_THz
		CombinedESD_pJ_THz	% Sum over annuli
		IntensitySpectralDensity
		TemporalIntensity
		TemporalIntensityTL	% Transform limited version of TemporalIntensity
		CombinedTemporalIntensity	% Sum over annuli
		TemporalRootPower
		TBPTL			% TimeBandwidthProduct Transform Limited
		TBP				% TimeBandwidthProduct
		RequiredGDD		% GroupDelayDispersion (s^2)
		CalculatedGDD
		PeakWavelength	% Max intensity wavelength (m)
		CombinedPeakWavelength	% Max intensity wavelength based on CombinedESD_pJ_THz (m) 
		Power			% Pulse power [W]
		PeakPowerCoefficient
		PeakPower
		GFit			% An attempt to quantify how Gaussian a pulse is?
		Annuli
		NumberOfPulses
		SubPulseNumber
	end

	methods(Access = protected)
      % Override copyElement method:
      function cpObj = copyElement(obj)
         % Make a shallow copy of all properties
         cpObj = copyElement@matlab.mixin.Copyable(obj);
         % Make a deep copy of the Deep object
         cpObj.Medium = copy(obj.Medium);
		 cpObj.Beam = copy(obj.Beam);
	  end
	end

	methods
		%% Construction
		function obj = OpticalPulse(lasersrc,simWin)
			if nargin > 0
				obj.Source = lasersrc;
				obj.SimWin = simWin;
				obj.Name = lasersrc.Name + " " + obj.Name;
				obj.Beam = lasersrc.Beam.copy;
				obj.Medium = Optic("T","AR","air");
				obj.Medium.Name = obj.Name + " " + obj.Medium.Name;
				obj.Medium.simulate(simWin);
				% obj.Radius = laser.Waist;	% Currently removed to give control to beam
				t = simWin.Times;
				t_off = simWin.TimeOffset;
				str = lasersrc.SourceString;
				wPump = 2*pi*c / lasersrc.Wavelength;
				switch class(str)
					case 'function_handle'
						if strcmp(lasersrc.Constraint,'spectral')
							obj.SpectralField = str(simWin.Frequencies - lasersrc.Frequency);
						else
							obj.TemporalField = str(t);
						end
					case {'string','char'}
						if strcmp(str,"Gauss")
							obj.TemporalField = gaussPulse(t,lasersrc.Wavelength,lasersrc.LineWidth);
							lasersrc.Constraint = 'temporal';
						elseif strcmp(str,"Sech")
							obj.TemporalField = sechPulse(t,lasersrc.Wavelength,lasersrc.LineWidth);
							lasersrc.Constraint = 'temporal';
						else
							[~,obj.SpectralField] = specpulseimport(str,t,t_off,...
								simWin.Omegas,lasersrc.PhaseString);
						end
				end
				if strcmp(lasersrc.Constraint,'temporal')
						% Shift spectrum from reference to pump wavelength
						obj.TemporalField = obj.TemporalField .* exp(1i*(wPump-simWin.ReferenceOmega)*t);
				end
				if abs(lasersrc.PulseDuration) < obj.DurationTL
					obj.Duration = obj.DurationTL;
				else
					obj.Duration = lasersrc.PulseDuration;
				end
				[~,indexMax] = max(obj.TemporalIntensity);
				tmax = obj.SimWin.Times(indexMax);
				obj.applyGD(tmax); % Centre on max temporal component
				% Shift the pulse by simWin.TimeOffset
				obj.applyGD(obj.SimWin.TimeOffset); % obj.timeShift;
				% Apply calculated GDD to alter duration
				if obj.DurationCheck < abs(obj.Duration)
					testPulse = obj.writeto(0);
					testPulse.applyGDD(obj.RequiredGDD);
					obj.GDDCorrection = testPulse.AppliedGDD./testPulse.CalculatedGDD;
					% obj.GDDCorrection = obj.Duration./testPulse.DurationCheck;
					obj.applyGDD(obj.RequiredGDD);
				end
				if isempty(obj.Beam)
					obj.Radius = lasersrc.Waist;
				else
					obj.Radius = mean(obj.Beam.Radius,2);
				end
			end
			if isempty(obj.Source.Pulse)
				obj.Source.Pulse = obj;
			end
		end

		function addDims(obj,sz)
			% if obj.Annuli > 1
			% 	r = repmat(obj.Radius,sz);
			% 	obj.Radius = sum(obj.Radius);
			% 	obj.TemporalField = repmat(obj.TemporalField,sz);
			% 	obj.Radius = r;
			% else
				obj.TemporalField = repmat(obj.TemporalField,sz);
			% end
		end

		function nAnn = get.Annuli(obj)
			nAnn = length(obj.Source.Waist(:,1));
		end

		function nP = get.NumberOfPulses(obj)
			if ~isempty(obj.TemporalField)
				nP = length(obj.TemporalField(:,1)) ./obj.Annuli;
			else
				nP = length(obj.Radius(:,1));
			end
			nP = ceil(nP);
		end

		function pN = get.SubPulseNumber(obj)
			if ~obj.SubPulse
				pN = 1:obj.NumberOfPulses;
			else
				pN = obj.SubPulse;
			end
		end
		
		%% Propagation
		function propagate(obj,opt_tbl)
			if ~istable(opt_tbl)
				opt_tbl = table(opt_tbl);
			end
			Ek = obj.SpectralField;
			for ii = 1:width(opt_tbl)
				opt = opt_tbl.(ii);
				% Temp removed due to high overhead of FFTs and no effect on calculated outcome:
				% Ek = obj.refract(opt);
				if ~isa(opt,"Waveguide")
					bOp = exp(-1i*opt.Dispersion);
					if strcmp(opt.Regime,"T")
						MagOp = opt.Transmission .^ 0.5;
					else
						MagOp = opt.Reflection .^ 0.5;
					end
				else
					bOp = 1;
					MagOp = (opt.S1.Transmission.*opt.S2.Transmission) .^ 0.5;
				end
				Ek = MagOp .* bOp .* Ek;
			end
			obj.k2t(Ek);
		end

		function pulseOC = outputcouple(obj,optic)
			pulseOC = copy(obj);
			if strcmp(optic.Regime,"T")
				obj.propagate(optic);
				pulseOC.reflect(optic);
			else
				obj.propagate(optic);
				pulseOC.transmit(optic);
			end
		end

		function transmit(obj,optic)
			TE = optic.Transmission .^ 0.5;
			bOp = exp(-1i*optic.Dispersion);
			Ek = obj.SpectralField;
			Ek = TE .* bOp .* Ek;
			obj.k2t(Ek);
		end

		function reflect(obj,optic)
			RE = optic.Reflection .^ 0.5;
			bOp = exp(-1i*optic.Dispersion);
			Ek = obj.SpectralField;
			Ek = RE .* bOp .* Ek;
			obj.k2t(Ek);
		end

		function Ek = refract(obj,optic2)
			nr1 = obj.Medium.Bulk.RefractiveIndex;
			obj.Medium = optic2;
			nr2 = obj.Medium.Bulk.RefractiveIndex;
			% Ek = obj.SpectralField .* abs(sqrt(nr1./nr2));
			Ek = obj.SpectralField .* (sqrt(nr1./nr2));
			obj.k2t(Ek);
		end
		
		function set.Medium(obj,mat)
			obj.Medium = mat;
			if obj.BeamScaling
				obj.Beam.transfer(mat);
				if ~isempty(obj.Beam)
					obj.Radius =  mean(obj.Beam.Radius);
					fallback = 0;
				else
					fallback = 1;
				end
			else
				fallback = 1;
			end
			
			if fallback
				if isa(mat,"Waveguide")
					if isa(mat.ModeFieldDiameter,"function_handle")
						obj.Radius = mat.ModeFieldDiameter(obj.SimWin.Frequencies)./2;
					elseif any(mat.ModeFieldDiameter)
						obj.Radius = mat.ModeFieldDiameter./2;
					end
				else
					obj.Radius =  mean(obj.Source.Waist);
					% obj.Radius =  mean(obj.Beam.Radius);
				end
			end
			
		end

		function pDiff = diverge(obj,annDiv)
			pStart = obj.CombinedPower;
			pScale = ones(length(annDiv),obj.NumberOfPulses);
			% initialProfile = obj.Power./sum(obj.Power);
			P = reshape(obj.Power,obj.Annuli,obj.NumberOfPulses);
			TRP = reshape(obj.TemporalRootPower,obj.Annuli,obj.NumberOfPulses,[]);
			initialProfile = P./obj.CombinedPower';
			profileDeltas = initialProfile - annDiv;
			relWeights = profileDeltas./initialProfile;

			posID = (relWeights >= 0);
			posDiv = relWeights.*posID;
			% posDiv = reshape(posDiv,[],obj.NumberOfPulses);
			negDiv = relWeights.*~posID;
			% negDiv = reshape(negDiv,[],obj.NumberOfPulses);
			negWeights = negDiv./sum(negDiv,1);

			% NID = length(innerDiv);
			% totalP = sum(obj.Power);
			deficitP = P.*~posID;
			transferP = negWeights .* sum(posDiv.*(P.*posID));
			newP = deficitP+transferP;
			TRPtransfers = posDiv.*TRP;
			TRPtransfer = (sum(TRPtransfers,1));

			TRPtransfer = repmat(TRPtransfer,obj.Annuli,1);

			wTRPtransfer = reshape((negWeights.*TRPtransfer),[],obj.SimWin.NumberOfPoints);

			obj.TemporalRootPower(~posID,:) = wTRPtransfer(~posID,:) + obj.TemporalRootPower(~posID,:);

			pScale(posID) = (1 - posDiv(posID));
			pScale(~posID) = newP(~posID)./obj.Power(~posID);
 			obj.kscale(pScale.^0.5);

			pEnd = obj.CombinedPower;
			pDiff = pEnd - pStart;
		end

		function disperse(obj,phi)
			Ek = obj.SpectralField;
			bOp = exp(-1i*phi);
			Ek = bOp .* Ek;
			obj.k2t(Ek);
		end

		%% Transformation

		function timeShift(obj)
			Ek = obj.SpectralField;
			wPulse = 2*pi*c ./ obj.PeakWavelength;
			beta = obj.SimWin.TimeOffset .* (obj.SimWin.Omegas-wPulse);
			Ek = Ek .* exp(-1i .* beta);
			obj.k2t(Ek);
		end

		function applyGD(obj,gd)
			Ek = obj.SpectralField;
			% wPulse = 2*pi*c ./ obj.PeakWavelength;
			% beta = gd .* (obj.SimWin.Omegas-wPulse);
			% beta = gd .* obj.SimWin.RelativeOmegas;

			beta = gd .* obj.SimWin.Omegas; % Necessary for degenerate OPO to work, i.e. correct!
			Ek = Ek .* exp(-1i * beta);
			obj.k2t(Ek);
		end
		
		function spectralShift(obj,lam)
			wNew = 2*pi*c / lam;
			wOld = 2*pi*c / obj.PeakWavelength(1);
			t = obj.SimWin.Times;
			Et = obj.TemporalField;
			Et = Et .* exp(1i*(wNew-wOld)*t);
			% Et = Et .* exp(-1i*(wNew-wOld)*t);
			obj.TemporalField = Et;
		end

		function applyGDD(obj,gdd)
			Ek = obj.SpectralField;
			wPeak = 2*pi*c./obj.PeakWavelength;
			chirpArg = 0.5.*gdd.*(obj.SimWin.Omegas - wPeak).^2;
			% chirpArg = 0.5.*gdd.*(obj.SimWin.RelativeOmegas).^2;
			Ek = Ek .* exp(-1i.*chirpArg);
			% Ek = Ek .* exp(1i.*chirpArg);
			obj.k2t(Ek);
			obj.AppliedGDD = obj.AppliedGDD + gdd;
		end

		%% Analysis
		function I_avg = get.AverageIntensity(obj)
			% Heuristic "shape independent" pulse average intensity
			% N.B. depends on behaviour of fwhm function in duration check
			I_avg = obj.Energy ./ obj.Area ./ obj.DurationCheck ./2;

			% Or - to get the average intensity over fwhm
			% It_fwhm = within(obj.TemporalIntensity,obj.SimWin.TimeOffset+(obj.DurationCheck.*[-0.5,0.5]),obj.SimWin.Times);
			% Ip_fwhm = sum(It_fwhm).*obj.SimWin.DeltaTime./obj.DurationCheck;

		end
		
		function I_max = get.PeakIntensity(obj)
			I_max = max(obj.TemporalIntensity,[],2);
		end

		function Ek = get.SpectralField(obj)
			n = obj.SimWin.NumberOfPoints;
			n = 2*n;
			% Ek = fftshift(fft(obj.TemporalField,n,2),2);
			%%% Shifting *before* the fft moves zero-shifted phase to the
			%%% centre of the window rather than the edge. Still a valid
			%%% transform due to the Fourier shift theorem.
			Ek = fftshift(fft(fftshift(obj.TemporalField,2),n,2),2);
			% Ek = fftshift(ifft(fftshift(obj.TemporalField,2),n,2),2);
			% Ek = Ek.*n;
			if n > obj.SimWin.NumberOfPoints
				Ek = Ek(:,1:2:end,:);
			end
		end

		function set.SpectralField(obj,Ek)
			obj.k2t(Ek);
		end

		function k2t(obj,Ek)
			n = obj.SimWin.NumberOfPoints;
			n = 2*n;
			% Et = ifftshift(ifft(Ek,n,2),2);
			%%% Shifting *before* the fft moves zero-shifted phase to the
			%%% centre of the window rather than the edge. Still a valid
			%%% transform due to the Fourier shift theorem.
			Et = ifftshift(ifft(ifftshift(Ek,2),n,2),2);
			% Et = ifftshift(fft(ifftshift(Ek,2),n,2),2);
			% Et = Et./n;
			if n > obj.SimWin.NumberOfPoints
				Et = 2*Et(:,1:2:end,:);
			end
			obj.TemporalField = Et;
		end

		function sp = get.SpectralPhase(obj)
			sp = unwrap(angle(obj.SpectralField(obj.SubPulseNumber,:)),[],2);
			sp = gather(sp);
			% sp = sp - min(sp(obj.SimWin.Lambdanm>obj.SimWin.SpectralLimits(1)));
		end

		function set.SpectralPhase(obj,phi)
			EkMag = abs(obj.SpectralField);
			Ek = EkMag.*exp(1i*phi);
			obj.k2t(Ek);
		end

		function tp = get.TemporalPhase(obj)
			if ~isempty(obj.TemporalField)
				tp = unwrap(angle(obj.TemporalField(obj.SubPulseNumber,:)),[],2);
				tp = gather(tp);
			else
				tp = [];
			end
		end
		
		function set.TemporalPhase(obj,phi)
			EtMag = abs(obj.TemporalField);
			% Et = EtMag.*exp(-1i*phi);
			Et = EtMag.*exp(1i*phi);
			obj.TemporalField = Et;
		end

		function lam_max = get.PeakWavelength(obj)
			[~,lam_index] = max(obj.EnergySpectralDensity,[],2);
			lam_max = obj.SimWin.Wavelengths(lam_index)';
		end

		function gdd = get.RequiredGDD(obj)
			chrp = abs(sqrt( (obj.Duration .^ 2 ./ obj.DurationCheck .^ 2) - 1));
			sig_fact = obj.GFit;

			%%% will need to update to work as a function of pulse profile
			%%% Gaussian would use 2*sqrt(log(2))
			% sig_fact = 2*sqrt(2*log(2));

			%%% Sech uses 1 + sqrt(2) = 2.4142
			gdd = abs(chrp .* ((obj.DurationTL./(2*sqrt(log(2.4142)))).^2));
			% sig_fact = sig_fact./(2^0.25);

			% gdd = abs(chrp .* (obj.DurationTL./sig_fact).^2) * 2;
			gdd = gdd .* obj.GDDCorrection;
			if obj.DurationCheck > obj.Duration
				gdd = -gdd;
			end

		end

		function gdd = get.CalculatedGDD(obj)
			chrp = sqrt( (obj.DurationCheck .^ 2 ./ obj.DurationTL .^ 2) - 1);
			sig_fact = obj.GFit;

			%%% will need to update to work as a function of pulse profile
			%%% Gaussian would use 2*sqrt(log(2)), 
			% sig_fact = 2*sqrt(2*log(2));

			%%% Sech uses 1 + sqrt(2) = 2.4142
			gdd = abs(chrp .* ((obj.DurationTL./(2*sqrt(log(2.4142)))).^2));
			% sig_fact = sig_fact./(2^0.25);

			% gdd = abs(chrp .* (obj.DurationTL./sig_fact).^2) * 2;
			gdd = gdd .* obj.GDDCorrection;
		end

		function EtTL = get.TemporalFieldTL(obj)
			Ek = obj.SpectralField;
			EkMag = abs(Ek).*exp(1i*1);
			n = obj.SimWin.NumberOfPoints;
			n = 2*n;
			Et = ifft(ifftshift(EkMag,2),n,2);
			% Et = fft(ifftshift(EkMag,2),n,2);
			if n > obj.SimWin.NumberOfPoints
				EtTL = 2*Et(:,1:2:end,:);
			end
			EtTL = fftshift(EtTL,2);
			% EtTL = (fftshift(ifft(ifftshift(EkMag))));
		end
		
		function It = get.TemporalIntensity(obj)
			% Physically correct to use simulation's group index
			nr = obj.Medium.Bulk.RefractiveIndex(obj.SimWin.ReferenceIndex); 
			Esq2I = abs(nr).*c.*eps0 / 2;
			It = Esq2I .* (abs(obj.TemporalField(obj.SubPulseNumber,:))).^2;
		end

		function It_TL = get.TemporalIntensityTL(obj)
			% Physically correct to use simulation's group index
			nr = obj.Medium.Bulk.RefractiveIndex(obj.SimWin.ReferenceIndex); 
			Esq2I = abs(nr).*c.*eps0 / 2;
			It_TL = Esq2I .* (abs(obj.TemporalFieldTL)).^2;
		end
		
		function tRootP = get.TemporalRootPower(obj)
			rootPmag = sqrt(obj.TemporalIntensity .* obj.Area(obj.SubPulseNumber,:));
			tRootP = rootPmag .* exp(1i.*obj.TemporalPhase);
		end

		function set.TemporalRootPower(obj,tRootP)
			% Physically correct to use simulation's group index
			nr = obj.Medium.Bulk.RefractiveIndex(obj.SimWin.ReferenceIndex); 
			Esq2I = abs(nr).*c.*eps0 / 2;
			EtMag = abs(tRootP) ./ sqrt(Esq2I .* obj.Area);
			EtPhi = unwrap(angle((tRootP)));
			obj.TemporalField = EtMag;
			obj.TemporalPhase = EtPhi;
		end

		function Qe = get.Energy(obj)
			Qe = sum(obj.EnergySpectralDensity,2)*obj.SimWin.DeltaNu;
		end

		function ESD = get.EnergySpectralDensity(obj)
			EkSq = (abs(obj.SpectralField(obj.SubPulseNumber,:))).^2;
			A = obj.Area(obj.SubPulseNumber,:);
			frep = obj.Source.RepetitionRate;
			dt = obj.SimWin.DeltaTime;
			np = obj.SimWin.NumberOfPoints;
			df = obj.SimWin.DeltaNu;
			% % Physically correct to use simulation's group index
			% nr = obj.Medium.Bulk.RefractiveIndex(obj.SimWin.ReferenceIndex); 
			nr = obj.Medium.Bulk.RefractiveIndex;
			[~,U,Ik] = I2pow(EkSq,nr,A,frep,dt,np);
			ESD = Ik ./ df;
		end

		function ISD = get.IntensitySpectralDensity(obj)
			A = obj.Area;
			EFSD = obj.EnergySpectralDensity ./ A;	% Correctly gives average Energy flux spectral density [J/m^2/Hz]
			% frep = obj.Source.RepetitionRate;
			% ISD_beam = EFSD .* frep;				% Average ISD of the pulse train
			ISD = EFSD.* obj.PeakPowerCoefficient ./ obj.DurationCheck;		% Average ISD of pulse
		end

		function P = get.Power(obj)
			P = obj.Energy * obj.Source.RepetitionRate;
		end

		function PPC = get.PeakPowerCoefficient(obj)
			% FWHM / t_eff (square wave equivalent duration)
			PPC = obj.PeakIntensity./((sum(obj.TemporalIntensity,2).*obj.SimWin.DeltaTime./obj.DurationCheck));
		end

		function PP = get.PeakPower(obj)
			PP = obj.Energy * obj.PeakPowerCoefficient / obj.DurationCheck;
		end

		function dNu = get.FrequencyFWHM(obj)
			dNu = findfwhm(obj.SimWin.RelativeFrequencies,obj.EnergySpectralDensity);
		end

		function dLambda = get.WavelengthFWHM(obj)
			dLambda = findfwnm(obj.SimWin.Wavelengths,obj.EnergySpectralDensity,0.5);
		end

		function dtLambda = get.WavelengthFWTM(obj)
			dtLambda = findfwnm(obj.SimWin.Wavelengths,obj.EnergySpectralDensity,0.1);
		end

		function dtTL = get.DurationTL(obj)
			dtTL = findfwhm(obj.SimWin.Times,obj.TemporalIntensityTL);
		end

		function dt = get.DurationCheck(obj)
			dt = findfwhm(obj.SimWin.Times,obj.TemporalIntensity);
		end

		function tbptl = get.TBPTL(obj)
			tbptl = obj.FrequencyFWHM .* obj.DurationTL;
		end

		function tbp = get.TBP(obj)
			tbp = obj.FrequencyFWHM .* obj.DurationCheck;
		end

		function a = get.Area(obj)
			a = pi * (obj.Radius .^ 2);
			a = repmat(a,obj.NumberOfPulses,1);
		end

		function set.Radius(obj,r)
			x = obj.Radius./r;
			obj.Radius = r;
			% obj.Beam.Radius = obj.Radius;
			if length(x) > 1
				x = repmat(x,obj.NumberOfPulses,1);
				obj.kscale(x);
			else
				obj.tscale(x);
			end
		end

		function tscale(obj,x)
			EtMag = abs(obj.TemporalField);
			EtMag = EtMag.*x;
			phi = obj.TemporalPhase;
			obj.TemporalField = EtMag;
			obj.TemporalPhase = phi;
		end

		function kscale(obj,x)
			EkMag = abs(obj.SpectralField);
			EkMag = EkMag.*x(:);
			phi = obj.SpectralPhase;
			Ek = EkMag.*exp(1i*phi);
			obj.SpectralField = Ek;
		end

		function gf = get.GFit(obj)
			sigmaITL = std(obj.SimWin.Times,obj.TemporalIntensityTL);
			% gf = obj.DurationTL./sigmaITL./(2*sqrt(2*log(2))); % i.e. gf/2.3548 s.t. gf for Gaussian = 1
			gf = obj.DurationTL./sigmaITL;

			% sigmaIntensity = std(obj.SimWin.Times,obj.TemporalIntensity);
			% gf = obj.DurationCheck ./ sigmaIntensity ./ (2*sqrt(2*log(2)));
		end

		%% Combining Pulses
		function add(obj,pulse)
			obj.TemporalRootPower = obj.TemporalRootPower + pulse.TemporalRootPower;
		end

		function minus(obj,pulse)
			% EkMag = abs(obj.SpectralField) - abs(pulse.SpectralField);
			% EkPhase = unwrap(angle(obj.SpectralField));
			% Ek = EkMag .* exp(1i * EkPhase);
			% obj.k2t(Ek)

			obj.TemporalRootPower = obj.TemporalRootPower - pulse.TemporalRootPower;

			% obj.TemporalField = obj.TemporalField - pulse.TemporalField;
		end

		function copyfrom(obj,pulse)
			obj.Medium = pulse.Medium;
			if obj.Radius ~= pulse.Radius
				obj.Radius = pulse.Radius;
			end
			obj.TemporalField = pulse.TemporalField;
		end

		function pulse = writeto(obj,gath)
			arguments
				obj
				gath = 1;
			end
			pulse = copy(obj);
			if gath
				pulse.gather;
			else

			end
		end

		function gather(obj)
			% obj.Duration = gather(obj.DurationCheck);
			obj.Duration = (obj.DurationCheck);
			obj.TemporalField = gather(obj.TemporalField);
		end


		%% Plotting
		function esd = get.ESD_pJ_THz(obj)
			y = abs(obj.EnergySpectralDensity*1e24);
			ids = obj.SimWin.IsNumIndex;
			y = y(:,ids);

			esd = gather(y);
			esd = permute(reshape(esd',length(y(1,:)),obj.Annuli,length(obj.SubPulseNumber)),[2 1 3]);
		end

		function cesd = get.CombinedESD_pJ_THz(obj)
			cesd = sum(obj.ESD_pJ_THz,1);
			cesd = permute(cesd,[3 2 1]);
			% cesd = squeeze(cesd);
			% cesd = cesd.';
		end

		function cIt = get.CombinedTemporalIntensity(obj)
			cIt = gather(obj.TemporalIntensity);
			if obj.Annuli > 1
				cIt = permute(reshape(cIt',[],obj.Annuli,length(obj.SubPulseNumber)),[3 1 2]);
				cIt = sum(cIt,3); 
			end
		end

		function clam_max = get.CombinedPeakWavelength(obj)
			[~,lam_index] = max(obj.CombinedESD_pJ_THz,[],2);
			clam_max = obj.SimWin.LambdanmPlot(lam_index)' * 1e-9;
		end

		function cP = get.CombinedPower(obj)
			P = gather(obj.Power);
			if obj.Annuli > 1
				P = reshape(P,obj.Annuli,length(obj.SubPulseNumber));
				cP = sum(P,1)';
			else
				cP = P;
			end
		end

		function [lmagPH,lphiPH,lTextH] = lplot(obj,lims,pulseN)
			arguments
				obj
				lims = [500 1600]
				pulseN = 1;
			end
			obj.SubPulse = pulseN;
			pulseN = 1;

			yyaxis left
			% lmagPH = plot(obj.SimWin.LambdanmPlot,obj.ESD_pJ_THz(pulseN,:));
			% lmagPH = plot(obj.SimWin.LambdanmPlot,obj.ESD_pJ_THz(:,:,pulseN));
			lmagPH = plot(obj.SimWin.LambdanmPlot,obj.CombinedESD_pJ_THz(pulseN,:));
			hold on
			xlabel('Wavelength / (nm)')
			ylabel('ESD / (pJ/THz)')
			hold off

			yyaxis right
			hold on
			lphiPH = plot(obj.SimWin.Lambdanm,obj.SpectralPhase(pulseN,:) - min(obj.SpectralPhase(pulseN,and(obj.SimWin.Lambdanm > lims(1),obj.SimWin.Lambdanm < lims(2)))));
			xlim(lims)
			ylabel('Relative Phase / rad')
			title(obj.Name + ' Spectral in ' + obj.Medium.Bulk.Material,"Interpreter","none")
			legend off
			updatepeaks(lmagPH);
			hold off

			yyaxis left
			xlim(lims)
			ylim('auto')
			
			obj.SubPulse = 0;
		end

		function [tmagPH,tphiPH,tTextH] = tplot(obj,pulseN,lims)
			arguments
				obj
				pulseN = 1;
				lims = [];
			end
			obj.SubPulse = pulseN;
			pulseN = 1;
			tFWHM = obj.DurationCheck(pulseN);
			[~,indexMax] = max(obj.CombinedTemporalIntensity(pulseN,:));
			tmax = obj.SimWin.Timesfs(indexMax);
			yyaxis left
			tmagPH = plot(obj.SimWin.Timesfs,obj.CombinedTemporalIntensity(pulseN,:));
			hold on

			if obj.CombinedPower(pulseN) > 1
				pstr = num2str(obj.CombinedPower(pulseN),'%.3g\x2009W');
			else
				pstr = num2str(obj.CombinedPower(pulseN).*1e3,'%.3g\x2009mW');
			end
			thin = char(8201);   % U+2009 thin space
			if tFWHM < 1e-12
    			fmt = ['%.3g' thin 'fs'];
    			tstr = num2str(tFWHM*1e15, fmt);
			else
    			fmt = ['%.3g' thin 'ps'];
    			tstr = num2str(tFWHM*1e12, fmt);
			end

			istr = {['Power = ',pstr],...
					['FWHM = ',tstr]};
			tTextH = text(0.69,0.85,istr,'Units','Normalized','FontSize',8,...
				'EdgeColor',"k",'Color',"k","BackgroundColor","w","Margin",1,"Clipping","on");

			if isempty(lims)
				lims = 4e15*[-tFWHM tFWHM];
			end
			
			if lims(1) > tmax || lims(2) < tmax
				lims = lims + tmax;
			end
			xlim(lims)
			% ylim([0 1.1*IMax+1])
			xlabel('Delay / (fs)')
			ylabel('Temporal Intensity / (W/m^2)')
			hold off

			yyaxis right
			hold on
			tphiPH = plot(obj.SimWin.Timesfs,obj.TemporalPhase(pulseN,:) - min(obj.TemporalPhase(pulseN,and(obj.SimWin.Timesfs > lims(1),obj.SimWin.Timesfs < lims(2)))));
			ylabel('Relative Phase / rad')
			title(obj.Name + ' Temporal in ' + obj.Medium.Bulk.Material,"Interpreter","none")
			hold off

			yyaxis left
			obj.SubPulse = 0;
		end

		function tlh = plot(obj,lamLims,pulseN,tlh)
			arguments
				obj
				lamLims = [500 1600];
				pulseN = 1;
				tlh = 0;
			end
	
			if ~isa(tlh,'matlab.graphics.layout.TiledChartLayout')
				figure
				tlh = tiledlayout(2,1);
			end
			% nexttile(tlh,1)
			nexttile(tlh)
			hold on
			obj.lplot(lamLims,pulseN);
			hold off
			% nexttile(tlh,2)
			nexttile(tlh)
			hold on
			obj.tplot(pulseN);
			hold off
		end

	
		function [specSurf,lnm,tfs,pSpec] = spectrogram(obj,varargin)
			persistent p
			if isempty(p)
				p = inputParser;
				default_wavlims = [300 6000];
				default_pulseN = 1;
				default_tlims = [min(obj.SimWin.Timesfs) max(obj.SimWin.Timesfs)];
				default_twin = 3000;
				default_plot = 1;
				default_reassign = 1;
				default_diffpulse = [];
				default_diffpulseN = 1;
	
				addOptional(p,'wavlims',default_wavlims);
				addOptional(p,'pulseN',default_pulseN);
				addOptional(p,'tlims',default_tlims);
				addOptional(p,'twin',default_twin);
				addOptional(p,'plotting',default_plot);
				addOptional(p,'reassign',default_reassign);
				addOptional(p,'diffpulse',default_diffpulse);
				addOptional(p,'diffpulseN',default_diffpulseN);
			end

			% Parse possible Axes input
			[cax,args,nargs] = axescheck(varargin{:});

			parse(p,args{:});

			wavlims = p.Results.wavlims;
			pulseN = p.Results.pulseN;
			tlims = p.Results.tlims;
			Tw_fs = p.Results.twin;
			plotting = p.Results.plotting;
			reassign = p.Results.reassign;
			diffpulse = p.Results.diffpulse;
			diffpulseN = p.Results.diffpulseN;

			if isempty(tlims)
				tlims = default_tlims;
			end

		
			Th_fs   = Tw_fs / 64;
			% Th_fs   = Tw_fs / 32;
			% Th_fs   = Tw_fs / 16;
			win_size = round(Tw_fs / (obj.SimWin.DeltaTime.*1e15));		% Segment size for each STFT
			hop_size = round(Th_fs / (obj.SimWin.DeltaTime.*1e15));		% Points to jump between segments
			num_olap = win_size - hop_size;						% Points of overlap between segments
			% nfft = 2^17;					% Number of DFT points
			nfft = 2^16;
			fs = 1/obj.SimWin.DeltaTime;	% Sampling rate

			f0 = obj.SimWin.Frequencies(obj.SimWin.ReferenceIndex);
			tshift = -((obj.SimWin.TemporalRange/2) + obj.SimWin.TimeOffset);

			% p_threshold = -70;	% ISD threshold in dB
			% p_threshold = -60;	% ISD threshold in dB
			p_threshold = -50;		% ISD threshold in dB

			obj.SubPulse = pulseN;
			x = obj.TemporalRootPower ./ sqrt(obj.Area(pulseN));	% Input signal for spectrogram
			obj.SubPulse = 0;

			%%% Pre t-windowing experiment %%%
			t_off_fs = obj.SimWin.TimeOffset.*1e15;
			tshift = (-range(tlims)/2 + t_off_fs).*1e-15;
			x = within(x,tlims+t_off_fs,obj.SimWin.Timesfs);
			if ~isempty(diffpulse)
				% diffx = diffpulse.TemporalRootPower(diffpulseN,:) ./ sqrt(diffpulse.Area(diffpulseN));
				diffpulse.SubPulse = diffpulseN;
				diffx = diffpulse.TemporalRootPower ./ sqrt(diffpulse.Area(diffpulseN));
				diffpulse.SubPulse = 0;
				diffx = within(diffx,tlims+t_off_fs,obj.SimWin.Timesfs);
			else
				diffx = [];
			end

			[freqs,times,pSpec] = pulsespec(x,win_size,num_olap,nfft,fs,reassign,p_threshold,diffx);


			freqs = freqs + f0;
			lambdas = (c./freqs).*1e9;
			lID = and(lambdas>wavlims(1),lambdas<wavlims(2));
			lnm = lambdas(lID);
			times = (times + tshift)*1e15;
			tID = and(times>tlims(1),times<tlims(2));
			tfs = times(tID);
			pSpec = pSpec(lID,tID);
			pSpec = gather(pSpec);
			% pSpec = smoothdata(pSpec,"movmedian",7);
			pMax = round(max(pSpec,[],'all')+1);
			% pMin = max(pMax-35,p_threshold);
			pMin = p_threshold;

			% figure
			if plotting
				if isempty(cax)
					cax = axes;
				end
				if isempty(cax.Children)
					pcolour(tfs,lnm,pSpec,cax);
					colormap hot
					shading interp
					colorbar
					clim([pMin pMax])
					xlabel("Time / fs")
					ylabel("Wavelength / nm")
					if reassign
						title("Reassigned-Frequency Pulse Spectrogram")
					else
						title("Pulse Spectrogram")
					end
				else
					cax.Children.CData = pSpec;
					cax.CLim = [pMin pMax];
				end
				specSurf = cax.Children;
			else
				specSurf = [];
			end
			
		end
	end

end