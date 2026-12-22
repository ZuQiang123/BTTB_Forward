clear
clc
tic
load('M1.mat')

% 建立正演矩阵
x = 1:256; y=1:256; z = -0.1;

dx = 1;  dy = 1;   dz = 1;% 立方体边长
Xc = x;  Yc = y;   Zc = 0.5:63.5;%立方体中心坐标
xi1 = Xc-dx/2; xi2 = Xc+dx/2;%积分起始位置
yi1 = Yc-dy/2; yi2 = Yc+dy/2;%积分起始位置
zi1 = Zc-dz/2; zi2 = Zc+dz/2;%积分起始位置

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



%% 正演计算

T = 0;
for an = 1:1      %立方体z方向，垂向
    for bn = 1:b
        for cn = 1:c %立方体x方向，北向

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
contourf(True1)%%画图查看训练数据
colorbar


save('True1','True1')

