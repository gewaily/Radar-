addpath('..\Radar--main\functions')
addpath('..\Radar--main\impairments\')

p = radar_params(1);
TF=6/5;
%% [range, speed, angle]
T = [50   35 30          
    45 25 0];
sigma=[10,1];
Pt=.1;
Gt=10;
Gr=10;
C=Pt*Gt*Gr*((p.lambda)^2)/ (((4*pi)^3));
unique_targets1=Frame(T,sigma,radar_params(1),Pt,Gt,Gr);
x1=zeros(size(unique_targets1,1),1);
y1=zeros(size(unique_targets1,1),1);
V1=zeros(size(unique_targets1,1),1);
Vmax1=p.lambda/(4*p.Tc);
for i = 1:size(unique_targets1, 1)
    sigam_det=(unique_targets1(i,4)* (unique_targets1(i,1).^4))/(C);
    fprintf('Target %d: Range = %.1f m, Velocity = %.1f m/s, Estimated Angle = %.1f deg,Power=%.3e Sigma=%.1f\n', ...
        i, unique_targets1(i,1), unique_targets1(i,2), unique_targets1(i,3),unique_targets1(i,4),sigam_det);
    V1(i)=unique_targets1(i,2);
   [x1(i),y1(i)]=pol2cart(deg2rad(unique_targets1(i,3)),unique_targets1(i,1));
end
unique_targets2=Frame(T,sigma,radar_params(TF),Pt,Gt,Gr);
x2=zeros(size(unique_targets2,1),1);
y2=zeros(size(unique_targets2,1),1);
V2=zeros(size(unique_targets2,1),1);
V = zeros(size(unique_targets2,1),1);
Vmax2=p.lambda/(4*TF*p.Tc);
for i = 1:size(unique_targets2, 1)
    sigam_det=(unique_targets2(i,4)* (unique_targets2(i,1).^4))/(C);

    V2(i)=unique_targets2(i,2);
      for j=-5:5
          for K=-6:6
              if abs((V1(i)+2*j*Vmax1)-(V2(i)+2*K*Vmax2))<1; V(i)=V2(i)+2*K*Vmax2; end
          end
      end
      fprintf('Target %d: Range = %.1f m, Velocity = %.1f m/s, Estimated Angle = %.1f deg,Power=%.3e Sigma=%.1f\n', ...
          i, unique_targets2(i,1), V(i), unique_targets2(i,3),unique_targets2(i,4),sigam_det);
    [x2(i),y2(i)]=pol2cart(deg2rad(unique_targets2(i,3)),unique_targets2(i,1));
end

figure();
scatter(x1, y1);
hold on
scatter(x2, y2);
axis([-100 100 -100 100])
