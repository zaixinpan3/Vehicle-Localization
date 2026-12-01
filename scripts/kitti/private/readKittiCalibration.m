function T=readKittiCalibration(path)
    lines=string(readlines(path));r=sscanf(extractAfter(lines(startsWith(lines,'R:')),'R:'),'%f');
    t=sscanf(extractAfter(lines(startsWith(lines,'T:')),'T:'),'%f');T=[reshape(r,3,3).',t;0,0,0,1];
end
