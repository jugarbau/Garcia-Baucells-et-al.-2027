function [centrosomesAPAngle] = angle_AP_centrosomes_axis(Centroid_X, Centroid_Y, Posterior, embryoI, Stats_e, fig_str)
if strcmp(fig_str, 'on')
    figure(2);
else
    figure('Visible', 'off'); % Create a hidden figure
end
imagesc(embryoI); axis image; set(gcf, 'Visible', fig_str); hold on
scatter(Posterior(1), Posterior(2), 'r')
% scatter(Stats_e.Centroid(1), Stats_e.Centroid(2), 'r')

% ellipse fit - calculate the ellipse line
theta = linspace(0,2*pi);
col = (Stats_e.MajorAxisLength/2)*cos(theta);
row = (Stats_e.MinorAxisLength/2)*sin(theta);
M = makehgtform('translate',[Stats_e.Centroid, 0],'zrotate',deg2rad(-1*Stats_e.Orientation));
D = M*[col;row;zeros(1,numel(row));ones(1,numel(row))];

% visualize the result
plot(D(1,:),D(2,:),'r','LineWidth',0.5)

hlen = Stats_e.MajorAxisLength/2;
xCentre = Stats_e.Centroid(1);
yCentre = Stats_e.Centroid(2);
cosOrient = cosd(Stats_e.Orientation);
sinOrient = sind(Stats_e.Orientation);
xcoord_embryo = xCentre + hlen * [cosOrient -cosOrient];
ycoord_embryo = yCentre + hlen * [-sinOrient sinOrient];
line(xcoord_embryo, ycoord_embryo, 'Color','red');

scatter(Centroid_X(1), Centroid_Y(1), 'g')
scatter(Centroid_X(2), Centroid_Y(2), 'g')
xcoord_cs = [Centroid_X(1), Centroid_X(2)]; 
ycoord_cs = [Centroid_Y(1), Centroid_Y(2)]; 
line(xcoord_cs, ycoord_cs, 'Color','green');

centrosomesAPAngle = wrapTo180((atan((ycoord_cs(2)-ycoord_cs(1))/(xcoord_cs(2)-xcoord_cs(1))) - ...
    atan((ycoord_embryo(2)-ycoord_embryo(1))/(xcoord_embryo(2)-xcoord_embryo(1)))) * 180/pi);
end 