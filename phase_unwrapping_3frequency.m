function [unwrap_h, unwrap_v] = phase_unwrapping_3frequency(wrap_h_64,wrap_h_63,wrap_h_56,...
    wrap_v_64,wrap_v_63,wrap_v_56,num_fringe)
% 三频相移 from Niu ZQ
% Modified by Chen Yunuo in 2021

[unwrap_h,fo_h] = unwrapping_optimization_three_fringe(wrap_h_64,wrap_h_63,wrap_h_56,num_fringe, 1);
[unwrap_v,fo_v] = unwrapping_optimization_three_fringe(wrap_v_64,wrap_v_63,wrap_v_56,num_fringe, 2);

for i = 1:size(unwrap_h, 1)
    for j = 1:size(unwrap_h, 2)
        if unwrap_h(i, j) < 0
            unwrap_h(i, j) = unwrap_h(i, j) + 2*num_fringe*pi;
        end
        if unwrap_v(i, j) < 0
            unwrap_v(i, j) = unwrap_v(i, j) + 2*num_fringe*pi;
        end
    end
end

% figure
% imagesc(unwrap_h)
% colormap(gray);title('y-direction Unwrapped phase');colorbar;
% figure
% imagesc(unwrap_v)
% colormap(gray); title('x-direction Unwrapped phase');colorbar;
% 检查相位是否连续
% figure
% plot(unwrap_h(1751:2156, 3521))
% figure
% plot(unwrap_v(1986, 3315:3717))

end