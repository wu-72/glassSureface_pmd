function pixelCoordinate=ConvertWorldCoordinate2Pixel(worldCoordinate,insParam,extParam,isSolveScreen)
%worldCoordinate为N*3

% sumPixelNum=max(size(worldCoordinate));
sumPixelNum=size(worldCoordinate,1);

Rs2w=extParam(:,1:3);
Ts2w=extParam(:,4)';
%像平面坐标系inv(A)*B=A\B
screenCoordinateScreenPlaneSystem=(Rs2w)\(worldCoordinate'-repmat(Ts2w,sumPixelNum,1)');

if(isSolveScreen==1)
    screenCoordinateScreenPlaneSystem(3,:)=0;
end

pixelCoordinate=insParam*screenCoordinateScreenPlaneSystem;

pixelCoordinate=pixelCoordinate';
end
