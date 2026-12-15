function dets = detection_table_sl(rows, cols, angles, pw, n, r, speed, C)%#codegen
MAX_DETS = 32;
G_coh = sum(hann(256)) * sum(hann(128));
dets = zeros(MAX_DETS,5);

for k = 1:MAX_DETS
    if k > n
        break;
    end
    R  = r(rows(k));
    Pr = pw(k);
    dets(k,1) = R;
    dets(k,2) = speed(cols(k));
    dets(k,3) = angles(k);
    dets(k,4) = Pr;
    dets(k,5) = Pr * R^4 / C;
end
end