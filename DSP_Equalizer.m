fileName = input('Enter audio file name: ','s'); %s=reads string
[x,Fs] = audioread(fileName);

if size(x,2) > 1 %stereo not mono;
    x= (x(:,1) + x(:,2)) /2;
end
x= x(:);%guarantees x is a column vector 

fprintf('"%s" is loaded at sample rate %d Hz (%d samples)',fileName, Fs, length(x));

mode = input('Select mode (1= Preset mode containing 8 bands, 2= Custom 4-12 bands): ');
while mode~=1 && mode~=2
    fprintf('Invalid mode selected! Please enter either 1 or 2: ');
    mode = input('Select mode (1= Preset mode containing 8 bands, 2= Custom 4-12 bands): ');
end    

if mode == 1 %preset mode
    bandEdges= [0,200,500,1000,2000,4000,6000,10000,20000];
    bandNum = length(bandEdges) - 1; %1band=1range
elseif mode == 2 %custom
  bandNum = input('Enter number of bands (4-12): ');
  while bandNum <4 || bandNum > 12 
      disp('Invalid! Number of bands must be between 4 and 12.');
      bandNum = input('Enter number of bands (4-12): ');
  end
  %bandNum = number of bands (-1)
  %bandEdges = each freq label (+1)
  %bands range 0--20k
  bandEdges = zeros(1,bandNum +1);
  bandEdges(1)=0;
  bandEdges(end)=20000;
  
  for b = 2:bandNum %matlab starts count @1 & bandNum = bandEdges-1
      fprintf('Enter frequency edge %d in Hz (range from %g till 20000): ', b, bandEdges(b-1));
      edgeValue = input(' ');
      while edgeValue <= bandEdges(b-1) || edgeValue >= 20000 
          fprintf('Invalid! Value must be greater than %g and less than 20000', bandEdges(b-1));
          edgeValue = input(' ');
      end
      bandEdges(b) = edgeValue;% stores newly entered value in bandEdges row vector
  end

end

fprintf('Successfully configured %d frequency bands.\n', bandNum);
%gain
gainsDb = zeros(1, bandNum);%1 gain for each band
for b = 1:bandNum
    fprintf('Enter gain in dB for Band %d (%g - %g): ', b, bandEdges(b), bandEdges(b+1));
    gainsDb(b) = input(' ');
end

filterType = input('Enter filter type (1= FIR, 2= IIR): ');
while filterType ~=1 && filterType~=2 
    fprintf('Invalid filter type! Please enter either 1 or 2.\n');
    filterType = input('Select filter type (1 = FIR, 2 = IIR): ');
end
if filterType == 1
    fprintf('Selected FIR filter configuration.\n');  
else
    fprintf('Selected IIR filter configuration.\n');
end
%filter order selection
orderMode = input('Filter order: 1= Default, 2= Custom: ');
while orderMode~= 1 && orderMode ~= 2 
    fprintf('Invalid order mode! Please enter either 1 or 2.\n');
    orderMode = input('Filter order: 1= Default, 2= Custom: ');
end

if orderMode == 1
    if filterType == 1
        order = 64;
    else
        order = 4;
    end
    fprintf('Using default filter order: %d\n', order);
else
    order = 0
    while isempty(order) || order <= 0 
    order = input('Enter a positive integer filter order: ');
    end
    fprintf('Using custom filter order: %d\n', order);
end

%output sample rate modification
Fs_og = Fs;
fprintf('Original sample rate Fs = %g Hz (Nyquist = %g Hz).\n', Fs_og, Fs_og / 2);
fprintf('Select output sample rate option:\n');
fprintf(' 1 = keep original (%g Hz)\n', Fs_og);
fprintf(' 2 = multiply by 4 (%g Hz)\n', 4 * Fs_og);
fprintf(' 3 = half (divide by 2) (%g Hz)\n', 0.5 * Fs_og);
fprintf(' 4 = Enter custom sample rate (Hz)\n');

option = input('Enter option(1-4): ');
while option<1 || option>4 || isempty(option)
    fprintf('Invalid option! please enter a number from 1 to 4\n');
    option = input('Enter option(1-4): ');
end

switch option
    case 1
        Fs_out = Fs_og;
    case 2
        Fs_out = 4*Fs_og;
    case 3
        Fs_out = 0.5*Fs_og;
    case 4
        Fs_out = input('Enter custom output sample rate (Hz): ');
        while Fs_out <=0 || isempty(Fs_out)
            fprintf('Invalid input! Please enter value greater than 0.\n');
            Fs_out = input('Enter custom output sample rate (Hz): ');
        end

end

if Fs_out ~= Fs_og
    %manual linear interpolation; only if Fs changed
    oldLen = length(x);
    newLen = max(1, round(oldLen * Fs_out / Fs_og));
    xResampled = zeros(newLen, 1);
   
    for n = 1:newLen
        srcPos = 1 + (n - 1) * (Fs_og / Fs_out);
        idxLow = floor(srcPos);
        idxHigh = idxLow + 1;
        frac = srcPos - idxLow;

        if idxLow < 1
            xResampled(n) = x(1);
        elseif idxHigh > oldLen
            xResampled(n) = x(oldLen);
        else
            xResampled(n) = (1 - frac) * x(idxLow) + frac * x(idxHigh);
        end
    end

    x = xResampled;
    Fs = Fs_out;
    fprintf('Resampled audio to Fs = %g Hz (%d samples).\n', Fs, length(x));
else
    fprintf('Kept sample rate at Fs = %g Hz.\n', Fs);
end
%check nyquist after final fs is set

if bandEdges(end) > (0.5*Fs_out) %not enough samples/cycle; against nyquist
        fprintf('Warning! Top band edge (%g Hz) exceeds new Nyquist (%g Hz).\n', bandEdges(end), Fs_out / 2);
    end
%Fs and x are now finalized;    
%FILTER DESIGN
% temporary pass-through until filter function is linked
% (remove `y = x;` once their function returns the equalized signal `y`):
y=x;
y = y(:);
if isempty(y) || any(isnan(y))
    error('Output signal y is empty or contains NaN values.');
end
%prevent digital clipping if band boosts push peak amplitude above 1
peakVal = max(abs(y));
if peakVal > 1
    y = y / peakVal;
    fprintf('Peak amplitude was %.3f (> 1.0); normalized to prevent clipping.\n', peakVal);
else
    fprintf('Peak amplitude is %.3f (safe within [-1, 1]).\n', peakVal);
end
%save
outputFile = 'equalized_speech.wav';
audiowrite(outputFile, y , round(Fs));
fprintf('Saved output audio to "%s" at Fs = %g Hz.\n', outFile, Fs);




    

    





  
  
