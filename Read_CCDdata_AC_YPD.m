function [Img_ccd_h_highest_freq, Img_ccd_h_middle_freq, Img_ccd_h_lowest_freq, Img_ccd_v_highest_freq, Img_ccd_v_middle_freq, Img_ccd_v_lowest_freq] = ...
    Read_CCDdata_AC_YPD(pathC, fringe_freqs, n_step, format)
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
        Img_ccd_v_highest_freq(:, :, ii)= double(imread(sprintf('%sv_%d_%d.%s', pathC, highest_freq, ii, format)));
        Img_ccd_v_middle_freq(:, :, ii) = double(imread(sprintf('%sv_%d_%d.%s', pathC, middle_freq, ii, format)));
        Img_ccd_v_lowest_freq(:, :, ii) = double(imread(sprintf('%sv_%d_%d.%s', pathC, lowest_freq, ii, format)));
        Img_ccd_h_highest_freq(:, :, ii) = double(imread(sprintf('%sh_%d_%d.%s', pathC, highest_freq, ii, format)));
        Img_ccd_h_middle_freq(:, :, ii) = double(imread(sprintf('%sh_%d_%d.%s', pathC, middle_freq, ii, format)));
        Img_ccd_h_lowest_freq(:, :, ii) = double(imread(sprintf('%sh_%d_%d.%s', pathC, lowest_freq, ii, format)));
    end
end