function [Tem] = Kernel_Mag(x0, y0, z0, x1, y1, z1, x2, y2, z2)

% 计算单个矩形棱柱体产生的重力场各分量（不含密度因子）
% 输入：
%   x0, y0, z0 - 观测点坐标 (z轴向下为正)
%   x1, y1, z1 - 棱柱体最小角点坐标
%   x2, y2, z2 - 棱柱体最大角点坐标

isigns = [-1, 1];

% 坐标差（观测点减去棱柱体角点）
x = [x1 - x0, x2 - x0];
y = [y1 - y0, y2 - y0];
z = [z1 - z0, z2 - z0];


Tem1 = 0.0; Tem2 = 0.0; Tem3 = 0.0;
Tem4 = 0.0; Tem5 = 0.0; Tem6 = 0.0;




for ix = 1:2
    for iy = 1:2
        for iz = 1:2

            R = sqrt(x(:,ix).^2 + y(:,iy).^2 + z(iz)^2);
            ijk = isigns(ix) * isigns(iy) * isigns(iz);

            temp1 = atan(x(:,ix)./(z(iz)+y(:,iy)+R));
            temp2 = atan((y(:,iy))./((x(:,ix))+(z(iz))+R));
            temp3 = atan(((x(:,ix))+(y(:,iy))+R)./(z(iz)));
            temp4 = log((x(:,ix))+R);
            temp5 = log((y(:,iy))+R);
            temp6 = log((z(iz))+R);

            Tem1 = Tem1 + ijk * ( temp1 );
            Tem2 = Tem2 + ijk * ( temp2 );
            Tem3 = Tem3 + ijk * ( temp3 );
            Tem4 = Tem4 + ijk * ( temp4 );
            Tem5 = Tem5 + ijk * ( temp5 );
            Tem6 = Tem6 + ijk * ( temp6 );


        end
    end
end

Tem=[Tem1,Tem2,Tem3,Tem4,Tem5,Tem6].*100;
















