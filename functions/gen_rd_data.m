%function takes one row for each target & returns a Ns x Nc x Nrx cube 
% target = [range(m) speed(m/s) angle(degrees)]
function [x ,antenna1 ,antenna2 ,antenna3 ,antenna4]=gen_rd_data(targets,sigma,p,Pt,Gt,Gr)

%cube
x = zeros(p.Ns, p.Nc, p.Nrx);

C=Pt*Gt*Gr*((p.lambda)^2)/ (((4*pi)^3));
slow = 0:p.Nc-1;          % row    (1 x Nc)
fast = (0:p.Ns-1).';      % column (Ns x 1)
ant = reshape(0:p.Nrx-1, 1, 1, p.Nrx);
for index = 1:size(targets,1)
    Pr=(C*sigma(index)) /(targets(index,1).^4);
    A=sqrt(Pr);

    %phase shift between antennas
    delta_w = pi*ant*sind(targets(index,3)); 
    
    % doppler frequency
    fd = 2*targets(index,2)*p.fc/p.c; 
    
     % beat frequency
    fb = 2*p.S*targets(index,1)/p.c;

    %Phase due to all the effects
    phase = 2*pi*fb*fast/p.fs + 2*pi*fd*slow*p.Tc + delta_w;                        % this target's Nc x Ns phase
    x = x + A* exp(1j*phase);          
end
antenna1 = x(:,:,1);
antenna2 = x(:,:,2);
antenna3 = x(:,:,3);
antenna4 = x(:,:,4);
end