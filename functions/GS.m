function [g , phi] = GS(x) %%Gram-Schmidt
I=real(x(:));
Q=imag(x(:));
I=I-mean(I);
Q=Q-mean(Q);
g=sqrt(mean(Q.^2)/mean(I.^2));
phi=asin(mean(I.*Q)/sqrt(mean(I.^2)*mean(Q.^2)));
