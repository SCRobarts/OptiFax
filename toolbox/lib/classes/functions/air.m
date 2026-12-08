% AIR.M 
%
%	Helper function to tidy up the process of adding
%	spaces between cavity optics.
%
%	Sebastian C. Robarts 2025 - sebrobarts@gmail.com
function air_opt = air(L)
	air_opt = Optic("T","AR","air",L);
	if L >= 1e-1
		air_opt.Name =  [num2str(L) 'm Space'];
	elseif L >= 1e-4
		air_opt.Name =  [num2str(L*1e3) 'mm Space'];
	else
		air_opt.Name =  [num2str(L*1e6) 'um Space'];
	end
end