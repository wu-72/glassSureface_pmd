function [unwrapresult,fo] = unwrapping_optimization_three_fringe(wrap_ccd_max,wrap_ccd_max_1,wrap_ccd_max_sqrt_max,num,dire)
% Modified by Chen Yunuo in 2021
% dire：为1展开竖直方向，为2展开水平方向
% ifone：外差后周期是否为1
    Nf1=[num, num-1, num-sqrt(num)];
    ph(:,:,1) = Heterodyne( wrap_ccd_max, wrap_ccd_max_1,0,dire, 1);  % Lamda01,相位1
%     ph(:,:,1) = unwrap(ph(:,:,1), [], dire); % 没用
    ph(:,:,2) = Heterodyne( wrap_ccd_max, wrap_ccd_max_sqrt_max,0,dire, 0);  % Lamda02
    ph(:,:,3) = wrap_ccd_max;   
    nnf(1) = Nf1(1) - Nf1(2);
    nnf(2) = Nf1(1) - Nf1(3);
    nnf(3) = Nf1(1);
    fo = OptimumFreqUnwrap( ph, nnf, 3);
    unwrapresult = fo(:,:,3).*(2*pi) + wrap_ccd_max;
end