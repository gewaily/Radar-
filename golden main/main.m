p = radar_params(1);
%% [range, speed, angle]
T = [36   5 30          
    30 -10 0];
A=[1,1];

[data ,antenna1 ,antenna2 ,antenna3 ,antenna4]=gen_rd_data(T,A,p);
[A1, X_doppler1, row1, col1, ~, ~,RD1]=all_imp(antenna1,T,p);
[A2, X_doppler2, row2, col2, ~, ~,RD2]=all_imp(antenna2,T,p);
[A3, X_doppler3, row3, col3, ~, ~,RD3]=all_imp(antenna3,T,p);
[A4, X_doppler4, row4, col4, range_axis, velocity_axis,RD4]=all_imp(antenna4,T,p);
Cube=cat(3,X_doppler1,X_doppler2,X_doppler3 ,X_doppler4);
[dets,row, col,unique_targets] = angle_estimation_noisy(row1 , col1 ,row2 , col2 ,row3 , col3 ,row4 , col4 ,Cube,range_axis,velocity_axis);

RD=(RD1+RD2+RD3+RD4)/4;

unique_targets;
Amp=zeros(size(row));
for i=1:size(row,2) 
Amp(i)=  RD(row(i),col(i));
end
Powerdb=20*log10(Amp./max(Amp(:)) + eps);
unique_targets=cat(2,unique_targets,Powerdb.');
for i = 1:size(unique_targets, 1)
    fprintf('Target %d: Range = %.1f m, Velocity = %.1f m/s, Estimated Angle = %.1f deg,Power=%.1f\n', ...
        i, unique_targets(i,1), unique_targets(i,2), unique_targets(i,3),unique_targets(i,4));
end