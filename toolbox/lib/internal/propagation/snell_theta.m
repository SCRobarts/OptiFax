function [theta_out] = snell_theta(theta_in,n2,n1)
arguments
	theta_in
	n2
	n1 = 1; 
end

n12 = n1./n2;
st1 = sind(theta_in);
st2 = n12.*st1;
theta_out = asind(st2);

end

