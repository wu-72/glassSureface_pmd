function  wrph=wrap_4step(fringepatternN)
fringepatternN1=fringepatternN(:,:,1);
fringepatternN2=fringepatternN(:,:,2);
fringepatternN3=fringepatternN(:,:,3);
fringepatternN4=fringepatternN(:,:,4);
numerator = (fringepatternN4 - fringepatternN2);
denominator = (fringepatternN1 - fringepatternN3);
% moddepth = sqrt( numerator.*numerator + denominator.*denominator);
wrph = atan2( numerator, denominator);
end