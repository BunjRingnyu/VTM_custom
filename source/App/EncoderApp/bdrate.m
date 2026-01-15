function bd = bdrate(R1, PSNR1, R2, PSNR2)
%BDRATE Compute Bjontegaard delta rate (BD-rate) in percent.
%   bd = bdrate(R1,PSNR1,R2,PSNR2)
%   Inputs:
%     R1,PSNR1: anchor rates and PSNR (4 points or more)
%     R2,PSNR2: test   rates and PSNR
%
%   Returns:
%     bd: average bitrate difference in % over overlapping PSNR range.

  R1 = R1(:); PSNR1 = PSNR1(:);
  R2 = R2(:); PSNR2 = PSNR2(:);

  % Sort by PSNR
  [PSNR1, idx1] = sort(PSNR1); R1 = R1(idx1);
  [PSNR2, idx2] = sort(PSNR2); R2 = R2(idx2);

  % Use log(rate)
  lR1 = log(R1);
  lR2 = log(R2);

  % Cubic fit
  p1 = polyfit(PSNR1, lR1, 3);
  p2 = polyfit(PSNR2, lR2, 3);

  % Integration interval (overlap)
  minP = max(min(PSNR1), min(PSNR2));
  maxP = min(max(PSNR1), max(PSNR2));

  if maxP <= minP
    error('No overlapping PSNR range.');
  end

  % Integrate polynomials
  p1i = polyint(p1);
  p2i = polyint(p2);

  int1 = polyval(p1i, maxP) - polyval(p1i, minP);
  int2 = polyval(p2i, maxP) - polyval(p2i, minP);

  avg_diff = (int2 - int1) / (maxP - minP);
  bd = (exp(avg_diff) - 1) * 100;
end
