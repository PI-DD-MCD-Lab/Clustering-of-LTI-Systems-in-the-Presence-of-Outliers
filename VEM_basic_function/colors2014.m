function [ rgb ] = colors2014( numbers )
%COLORS2014 Get RGB-values for 2014b default lineplot colors
%   Input vector with indexes, RGB-triplets are returned as rows.

colors = get(groot,'DefaultAxesColorOrder');

rgb = colors(numbers,:);

end

