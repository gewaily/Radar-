function [rows,cols,pw,n] =targets_selected_sl(cfar_masks,cube_noisy,r,speed)

mutual = cfar_masks(:,:,1) & cfar_masks(:,:,2) & ...
    cfar_masks(:,:,3) & cfar_masks(:,:,4);
[row,col] = find(mutual);
MAX_DETS = 32; %max num of detections

P4 = mean(abs(cube_noisy).^2, 3);
pw_c = P4(sub2ind(size(P4), row, col));
[~, order] = sort(pw_c, 'descend');
rb = row(order);
db = col(order);
pw_c = pw_c(order);

range_th = 1;
velocity_th = 1;
unique_targets = zeros(MAX_DETS, 2);   % [range speed] of the kept targets
unique_row = zeros(MAX_DETS, 1);
unique_col = zeros(MAX_DETS, 1);
unique_pw  = zeros(MAX_DETS, 1);
n_unique   = 0;
for i = 1:numel(rb)
    cand_range = r(rb(i));
    cand_vel   = speed(db(i));

    duplicate = false;
    if n_unique > 0
        range_diff    = abs(unique_targets(1:n_unique,1) - cand_range);
        velocity_diff = abs(unique_targets(1:n_unique,2) - cand_vel);
        if any((range_diff < range_th) & (velocity_diff < velocity_th))
            duplicate = true;
        end
    end

    if ~duplicate && n_unique < MAX_DETS
        n_unique = n_unique + 1;
        unique_targets(n_unique,:) = [cand_range, cand_vel];
        unique_row(n_unique) = rb(i);
        unique_col(n_unique) = db(i);
        unique_pw(n_unique)  = pw_c(i);
    end
end

rows = unique_row;
cols = unique_col;
pw   = unique_pw;
n    = uint32(n_unique);
end