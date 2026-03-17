function ccdCoordinateWorldSystem = ConvertPixel2WorldSystem(pixelCoordinate,insParam,extParam,isSolveScreen)
%pixelCoordinate Îª3*N£¬£¨Col,Row,1£© =>  (x,y,z)
%ÆÁÄ»fcÎª0
sumPixelNum=size(pixelCoordinate,2);
if size(pixelCoordinate,1)==2
    pixelCoordinate=[pixelCoordinate;ones(1,size(pixelCoordinate,2))];
end

Rc2w=extParam(:,1:3);
Tc2w=extParam(:,4)';
ccdCoordinateCameraSystem=insParam*pixelCoordinate;

if(isSolveScreen==1)
    ccdCoordinateCameraSystem=[ccdCoordinateCameraSystem(1,:);ccdCoordinateCameraSystem(2,:);ccdCoordinateCameraSystem(3,:)*0];
end

ccdCoordinateWorldSystem=Rc2w*ccdCoordinateCameraSystem+repmat(Tc2w,sumPixelNum,1)';
% ccdCoordinateWorldSystem=ccdCoordinateWorldSystem';
clear  ccdCoordinateCameraSystemWithoutZ ccdCoordinateCameraSystem ccdCoordinatePixelSystem
end

