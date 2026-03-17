% 20240115:CODE PEIDEYANG
% get_phase：三频外差法计算相位


function  [unwrap_h_masked, unwrap_v_masked, unwrap_h, unwrap_v, mask] = get_masked_phase_warp...
(pics_path, pics_format, fringe_freqs, unwrap_method, n_steps, erode, region, th,tform)
    [unwrap_h, unwrap_v]  = get_phase_warp(pics_path, pics_format, fringe_freqs, n_steps, unwrap_method, 0,tform);
    mask = get_phase_mask_warp(pics_path,n_steps,th,tform); % 计算mask
    if erode
        se = strel('square', 3);
        mask = imerode(mask, se);
    end
    unwrap_h_masked = mask.*unwrap_h;
    unwrap_v_masked = mask.*unwrap_v;
    unwrap_h_masked(unwrap_h_masked == 0)= nan; 
    unwrap_v_masked(unwrap_v_masked == 0)= nan; 
    if region ~= 0
        unwrap_h_masked = unwrap_h_masked.*region;
        unwrap_v_masked = unwrap_v_masked.*region;
    end
end