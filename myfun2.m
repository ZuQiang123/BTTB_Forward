function  y = myfun2(x,y,z,xi,yi,zi,I,D,I1,D1)
   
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
%该方法利用骆遥在文献中所给公式，计算长方体△T总场及其个方向导数。
%最终结果y是还没有进行上下限相减的结果，将在prism_magnetic子函数中进行计算。
%该子函数仅计算了长方体△T总场的数值，其他结果分别在dcz_myfun,dcx_myfun,dcy_myfun子函数中
%长方体大小即积分上下限，由main函数确定。


