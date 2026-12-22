% SUM_FORWARD Sum prism responses for the first x slice of M1.mat.
% This script clears the workspace and overwrites True1.mat (nT).
% See the tutorial for a full-volume comparison on a small grid.
clear
clc
tic
load('M1.mat')

% Set up the observation grid.
x = 1:256; y=1:256; z = -0.1;

dx = 1;  dy = 1;   dz = 1;  % Cell dimensions in km.
Xc = x;  Yc = y;   Zc = 0.5:63.5;  % Cell centers, positive z downward.
xi1 = Xc-dx/2; xi2 = Xc+dx/2;  % Integration limits along x.
yi1 = Yc-dy/2; yi2 = Yc+dy/2;  % Integration limits along y.
zi1 = Zc-dz/2; zi2 = Zc+dz/2;  % Integration limits along z.

a = length(Xc);    b = length(Yc);   c = length(Zc);
l = length(Xc);     v = length(Yc);

mNumber = b*a*c;    nNumber = l*v;
X = zeros(nNumber,1);
Y = zeros(nNumber,1);
aaa = 0;
for j=1:v
    for i=1:l
        aaa = aaa+1;

        X(aaa) = x(i);
        Y(aaa) = y(j);

    end
end

I = deg2rad(linspace(-10,10,a));
D = deg2rad(linspace(-10,10,b));

Ih = deg2rad(90);
Dh = deg2rad(0);

%% Direct analytical summation

T = 0;
for an = 1:1  % Only the first x slice is selected in this script.
    for bn = 1:b
        for cn = 1:c  % Depth index.

            g = prism_m(X,Y,z,xi1(an),xi2(an),...
                yi1(bn),yi2(bn),zi1(cn),zi2(cn),I(an),D(bn),I(an),D(bn));
            T = T+g*M1(an,bn,cn);
        end
    end
end

toc

True1 = zeros(a,b);

aaa = 0;
for j=1:b
    for i=1:a
        aaa = aaa+1;

        True1(i,j)  = T(aaa);

    end
end
figure()
contourf(True1)  % Plot the resulting anomaly in nT.
colorbar


save('True1','True1')
