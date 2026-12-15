function angles = angle_estimate_sl(cube_noisy,rows,cols,n)%#codegen
Nangle = 64;
MAX_DETS = 32;
angles = zeros(MAX_DETS,1);
angle_axis = asind(2*(-Nangle/2:Nangle/2-1).'/Nangle);
if n > 0
    rb = rows(1:n);
    db = cols(1:n);
    idx  = sub2ind(size(cube_noisy(:,:,1)), rb, db);
    rd2  = reshape(cube_noisy, [], size(cube_noisy,3));      % (Ns*Nc) x 4
    V    = rd2(idx, :);                      % one row per detection: its four antenna values
    spec = fftshift(fft(V, Nangle, 2), 2);
    [~, ia] = max(abs(spec), [], 2);
    angles_deg  = angle_axis(ia);
    angles_deg  = angles_deg(:);
    angles(1:n) = angles_deg;
end
end