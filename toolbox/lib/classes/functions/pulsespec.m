function [freqs,times,powerSpec] = pulsespec(x,win_size,num_olap,nfft,fs,reassign,p_threshold,diffx)
	arguments
    	x           (1,:)    %single	% variable-length row vector
    	win_size    (1,1)    double
    	num_olap    (1,1)    double
    	nfft        (1,1)    double
    	fs          (1,1)    double
    	reassign    (1,1)    double
    	p_threshold (1,1)    double
    	diffx		(1,:)    = []  %single	% also variable-length row vector
	end

% disp("x:");
% whos x
% 
% disp("win_size:");
% whos win_size
% 
% disp("num_olap:");
% whos num_olap
% 
% disp("nfft:");
% whos nfft
% 
% disp("fs:");
% whos fs
% 
% disp("reassign:");
% whos reassign
% 
% disp("p_threshold:");
% whos p_threshold

% win = gausswin(win_size,3);
win = gausswin(win_size,4);
% win = gausswin(win_size,5);
% win = win_size;
if reassign
	[~,freqs,times,powerSpec] = spectrogram(x,win,num_olap,nfft,fs,"reassigned",'centered','yaxis');
	p_threshold = p_threshold+20;
else
	[~,freqs,times,powerSpec] = spectrogram(x,win,num_olap,nfft,fs,'centered','yaxis');
end

% powerSpec = real(10*log10(powerSpec+eps));	% Convert to spectral density in dB/Hz
powerSpec = (10.*log10(powerSpec+eps));	% Convert to spectral density in dB/Hz
powerSpec(powerSpec<p_threshold) = p_threshold;	% Remove -Infs

	if ~isempty(diffx)
		x = diffx;
		if reassign
			[~,~,~,powerSpec2] = spectrogram(x,win,num_olap,nfft,fs,"reassigned",'centered','yaxis');
		else
			[~,~,~,powerSpec2] = spectrogram(x,win,num_olap,nfft,fs,'centered','yaxis');
		end
		powerSpec2 = real(10*log10(powerSpec2+eps));	% Convert to spectral density in dB/Hz
		powerSpec2(powerSpec2<p_threshold) = p_threshold;	% Remove -Infs
		powerSpec = powerSpec-powerSpec2;
	end


end

% freqs_stft = freqs;
% % --- Drop-in replacement for spectrogram() ---
% twin = hann(length(win) - mod(length(win)+1,2));   % force odd length
% fwin = hann(length(win) - mod(length(win)+1,2));   % force odd length
% % x_cpu = gather(x);
% x_cpu = x;
% f0 = 2.0394e+14;
% 
% % Heterodyne first (while fs is still huge)
% % t = (0:numel(x_cpu)-1) ./ fs;
% % x_bb = x_cpu .* exp(-1i*2*pi*f0.*t);
% 
% % Now downsample the baseband signal
% k = 8;
% x_ds = resample(x_cpu, 1, k);
% fs_ds = fs / k;
% 
% % if mod(win_size,2)
% % 	win_size = win_size + 1;
% % end
% 
% ntp = 2*length(twin);
% % nfp = (length(fwin)+1)/2;
% 
% % WVD on baseband signal
% % [d, freqs, times] = wvd(x_ds, fs_ds, 'smoothedPseudo', twin, fwin);
% [d, freqs, times] = wvd(x, fs, 'smoothedPseudo', twin, fwin, 'NumTimePoints', ntp, 'NumFrequencyPoints', win_size);
% % [d, freqs, times] = wvd(x_ds, fs_ds, 'smoothedPseudo');
% % [d, freqs, times] = wvd(x_ds, fs_ds);
% % powerSpec = abs(d);
% powerSpec = d;
% [powerSpec,freqs,times] = fsst(gather(x), fs, win);