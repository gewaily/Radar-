
p = radar_params();
%% [range, speed, angle]
T = [36   5 30 ;         
    30 -10 0 ];
A=[1 , 1];

[data ,antenna1 ,antenna2 ,antenna3 ,antenna4]=gen_rd_data(T,A);
[A1, X_doppler1, row1, col1, ~, ~]=all_imp(antenna1,T);
[A2, X_doppler2, row2, col2, ~, ~]=all_imp(antenna2,T);
[A3, X_doppler3, row3, col3, ~, ~]=all_imp(antenna3,T);
[A4, X_doppler4, row4, col4, range_axis, velocity_axis]=all_imp(antenna4,T);
Cube=cat(3,X_doppler1,X_doppler2,X_doppler3 ,X_doppler4);
dets = angle_estimation_noisy(row1 , col1 ,row2 , col2 ,row3 , col3 ,row4 , col4 ,Cube,T,range_axis,velocity_axis);
