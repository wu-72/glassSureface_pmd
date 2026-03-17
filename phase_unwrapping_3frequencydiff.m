function [unwrap_h, unwrap_v] = phase_unwrapping_3frequencydiff(wrap_ccd_h_64,wrap_ccd_h_63,wrap_ccd_h_56,...
    wrap_ccd_v_64,wrap_ccd_v_63,wrap_ccd_v_56,num_all_fringe)
% 三频外差 from Lang W

% 水平条纹展开竖直方向
Pw(:, :, 1) = wrap_ccd_h_56;
Pw(:, :, 2) = wrap_ccd_h_63;
Pw(:, :, 3) = wrap_ccd_h_64;
[unwrap_h] = UnwrapOnFreqDiffNew(Pw, num_all_fringe, 1, 'verticalDir');
figure
imagesc(unwrap_h)
colormap(gray); title('y-direction Unwrapped phase');colorbar;

% 竖直方向条纹展开水平方向
Pw(:, :, 1) = wrap_ccd_v_56;
Pw(:, :, 2) = wrap_ccd_v_63;
Pw(:, :, 3) = wrap_ccd_v_64;
[unwrap_v] = UnwrapOnFreqDiffNew(Pw, num_all_fringe, 1, 'horizontalDir');
figure
imagesc(unwrap_v)
colormap(gray); title('x-direction Unwrapped phase');colorbar;