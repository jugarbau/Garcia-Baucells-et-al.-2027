% Function to adjust saturation
function newRGB = adjustSaturation(rgb, factor)
    hsv = rgb2hsv(rgb); 
    hsv(2) = min(max(hsv(2) * factor, 0), 1); % Scale saturation but keep within [0,1]
    newRGB = hsv2rgb(hsv);
end