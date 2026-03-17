%% 获取相机拍到的镜面的mask，单反射面稳定，透明物体不行
% 调制度法计算相位mask
% 2023.11 by TingChen revised by PeideYang 2023/12/28
% n_steps 相移数
% Th 硬阈值
%%  Begin!
function [mask]=get_phase_mask_warp(picpath, n_steps, Th,tform)
    % 相机拍摄图片储存路径
    fname_C1 = picpath; 
    FileName = dir(fullfile(fname_C1, '*.bmp'));
    FileName = sort_nat({FileName.name});
    FileName = FileName(1:4); % 只要4张图来算调制度
    tar_image = imread(fullfile(fname_C1, FileName{1})); % 第一张图像

    [h, w, c] = size(tar_image); % 获取原图尺寸：高度h，宽度w，通道数c
        % 创建imref2d对象，指定输出图像的尺寸为原图尺寸（w列，h行），像素范围与原图一致
        output_view = imref2d([h, w]);
        % 若需要严格匹配原图的像素坐标（比如左上角为(1,1)），可显式设置：
        output_view.XWorldLimits = [1, w]; % x轴范围：1~w
        output_view.YWorldLimits = [1, h]; % y轴范围：1~h

    Iinit = imwarp(tar_image, tform, 'OutputView', output_view);
    ch = size(Iinit,3);
    I_sum = zeros(size(Iinit, 1), size(Iinit, 2));
    T0 = 0;T1 = 0;Inumber = 0;
    
    for j = 1:n_steps
        Inumber  = Inumber+1;
        Iname = fullfile(fname_C1, FileName{Inumber});
        if ch == 3
            Itemp = double(rgb2gray(imread(Iname)));
        else
            Itemp = double(imread(Iname));
        end
    
        T0 = T0 + Itemp*sin(2*pi*(j-1)/n_steps);
        T1 = T1 + Itemp*cos(2*pi*(j-1)/n_steps);
        I_sum = I_sum + Itemp;
    end
    modul_p = 2/n_steps*sqrt(T0.^2 + T1.^2);% 调制度
    % 硬阈值二值化
    mask = modul_p;
    mask(mask < Th)=0;
%     mask(mask > 0)=1;

figure;title("Mask")
imagesc(mask);title("mask");
% -------------------------- 添加形态学开运算wst --------------------------
% 1. 定义结构元素（根据实际空洞大小调整，此处用3×3矩形，可放大）
%se = strel('rectangle', [141, 141]);  % 结构元素大小：[行, 列]，3×3适合小空洞
se = strel('rectangle', [14, 14]);  % 结构元素大小：[行, 列]，3×3适合小空洞
% 2. 执行开运算（先腐蚀后膨胀）
mask = imopen(mask, se);  % 断开周围细小空洞，去除边缘空洞，只留中间区域

figure;title("Mask")
imagesc(mask);title("mask");

% ----------------------------------------------------------------------
% 
% %     中值滤波去噪点：会对相位结果造成影响，一次实验中可能会差个几百纳米（23um）
%     mask=medfilt2(mask,[3,3]);
% 找到最大的联通域的方法去噪。慢几秒钟
% 使用bwlabel函数找到连通域
[labels, ~] = bwlabel(mask);
% 计算每个连通域中像素值为1的数量
stats = regionprops(labels, 'Area');
% 找到最大的连通域标签
[~, maxIdx] = max([stats.Area]);
% 创建一个新的mask，只保留最大的连通域
mask = (labels == maxIdx);

figure;title("Mask")
imagesc(mask);title("mask");

% -------------------------- 添加形态学闭运算以及固定去掉头部区域wst --------------------------
% 1. 定义结构元素（根据实际空洞大小调整，此处用3×3矩形，可放大）
se = strel('rectangle', [44, 44]);  % 结构元素大小：[行, 列]，3×3适合小空洞
% 2. 执行开运算（先腐蚀后膨胀）
mask = imclose(mask, se);  % 断开周围细小空洞，去除边缘空洞，只留中间区域

% pmask = true(size(mask));  % 初始全true
% pmask(1:1000, 1:4000) = false;  % 矩形区域设为false
% mask = mask & pmask;   % 矩形区域置零

% 
% -----------------------------------

figure;title("Mask")
imagesc(mask);title("mask");

end



