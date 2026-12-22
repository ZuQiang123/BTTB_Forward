function  y = myfun2(x,y,z,xi,yi,zi,I,D,I1,D1)
% MYFUN2 Evaluate one corner term of the analytical prism solution.
% x, y, z are receivers and xi, yi, zi identify the corner.
% I, D and I1, D1 are magnetization and projection angles in radians.

k1 = 2*cos((I))*cos((D))...%L
    *cos((I1))*cos((D1));%l
k2 = 2*cos((I))*sin((D))...%M
    *cos((I1))*sin((D1));%m
k3 = 2*sin((I))*sin((I1));%N*n
k4 = sin((I))*cos((I1))*sin((D1))...%N*m
    +cos((I))*sin((D))*sin((I1));%M*n
k5 = sin((I))*cos((I1))*cos((D1))...%N*l
    +cos((I))*cos((D))*sin((I1));%L*n
k6 = cos((I))*sin((D))*cos((I1))*cos((D1))...%M*l
    +cos((I))*cos((D))*cos((I1))*sin((D1));%L*m


R = sqrt((x-xi).^2+(y-yi).^2+(z-zi).^2);
temp1 = atan((xi-x)./((zi-z)+(yi-y)+R));
temp2 = atan((yi-y)./((xi-x)+(zi-z)+R));
temp3 = atan(((xi-x)+(yi-y)+R)./(zi-z));
temp4 = log((xi-x)+R);
temp5 = log((yi-y)+R);
temp6 = log((zi-z)+R);

y=-k1.*temp1-k2.*temp2+k3.*temp3+k4.*temp4+k5.*temp5+k6.*temp6;
end
% The formula follows the analytical prism expression of Luo and Yao (2007).
% prism_m combines all eight corner terms with alternating signs.
% This routine evaluates a scalar contribution to the total-field anomaly.
% The caller supplies the prism bounds.
