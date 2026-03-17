function [Img_ccd_h_highest_freq, Img_ccd_h_middle_freq, Img_ccd_h_lowest_freq, Img_ccd_v_highest_freq, Img_ccd_v_middle_freq, Img_ccd_v_lowest_freq] = ...
    Read_CCDdata_AC_YPD_warp(pathC, fringe_freqs, n_step, format,tform)
%Code:20240113 PeideYang 读取三频图片
% 读取相机图片
%Begin!--------------------------------------------------------------------

highest_freq =fringe_freqs(3);
middle_freq = fringe_freqs(2);
lowest_freq = fringe_freqs(1);

% 获取图像的大小
[height, width, ~] = size(double(imread(sprintf('%sv_%d_%d.%s', pathC, lowest_freq, 1, format))));

%% 读取图片
Img_ccd_v_highest_freq = zeros(height, width, n_step);
Img_ccd_h_highest_freq = zeros(height, width, n_step);
Img_ccd_v_middle_freq = zeros(height, width, n_step);
Img_ccd_h_middle_freq = zeros(height, width, n_step);
Img_ccd_v_lowest_freq = zeros(height, width, n_step);
Img_ccd_h_lowest_freq = zeros(height, width, n_step);
    for ii = 1 : n_step
        tar_Img_ccd_v_highest_freq= double(imread(sprintf('%sv_%d_%d.%s', pathC, highest_freq, ii, format)));
        tar_Img_ccd_v_middle_freq = double(imread(sprintf('%sv_%d_%d.%s', pathC, middle_freq, ii, format)));
        tar_Img_ccd_v_lowest_freq = double(imread(sprintf('%sv_%d_%d.%s', pathC, lowest_freq, ii, format)));
        tar_Img_ccd_h_highest_freq= double(imread(sprintf('%sh_%d_%d.%s', pathC, highest_freq, ii, format)));
        tar_Img_ccd_h_middle_freq = double(imread(sprintf('%sh_%d_%d.%s', pathC, middle_freq, ii, format)));
        tar_Img_ccd_h_lowest_freq= double(imread(sprintf('%sh_%d_%d.%s', pathC, lowest_freq, ii, format)));

        [h, w, c] = size(tar_Img_ccd_v_highest_freq); % 获取原图尺寸：高度h，宽度w，通道数c
        % 创建imref2d对象，指定输出图像的尺寸为原图尺寸（w列，h行），像素范围与原图一致
        output_view = imref2d([h, w]);
        % 若需要严格匹配原图的像素坐标（比如左上角为(1,1)），可显式设置：
        output_view.XWorldLimits = [1, w]; % x轴范围：1~w
        output_view.YWorldLimits = [1, h]; % y轴范围：1~h

        Img_ccd_v_highest_freq(:, :, ii)= imwarp(tar_Img_ccd_v_highest_freq, tform, 'OutputView', output_view);
        Img_ccd_v_middle_freq(:, :, ii) = imwarp(tar_Img_ccd_v_middle_freq, tform , 'OutputView', output_view);
        Img_ccd_v_lowest_freq(:, :, ii) = imwarp(tar_Img_ccd_v_lowest_freq, tform , 'OutputView', output_view);
        Img_ccd_h_highest_freq(:, :, ii)= imwarp(tar_Img_ccd_h_highest_freq, tform, 'OutputView', output_view);
        Img_ccd_h_middle_freq(:, :, ii) = imwarp(tar_Img_ccd_h_middle_freq, tform , 'OutputView', output_view);
        Img_ccd_h_lowest_freq(:, :, ii) = imwarp(tar_Img_ccd_h_lowest_freq, tform , 'OutputView', output_view);
    end
end