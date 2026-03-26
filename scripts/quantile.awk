# Usage:
#   sort -n file | awk -v p=0.025 -f scripts/quantile.awk
# returns the p-quantile

BEGIN{
  if(p=="") p=0.5
}
{
  a[++n] = $1 + 0
}
END{
  if(n==0){ print "NA"; exit }
  # nearest-rank method
  k = int(p*n)
  if(k < 1) k = 1
  if(k > n) k = n
  print a[k]
}

