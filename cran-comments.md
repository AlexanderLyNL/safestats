## Test environments
* local macOS 15.7.9 M1 install, R 4.5.2
* devtools::check()
* devtools::release_checks()
* devtools::check_mac_release()
* devtools::check_win_release()
* rhub via Github Actions

## R CMD check results
There were no ERRORs, or WARNINGs. 


There was 1 NOTE. Win-builder (R-oldrelease) flags my 
email address again? It also mentions an invalid URL, but when I copy paste it, it does 
work. Nothing on Win-builder R-release and R-devel.

## Downstream dependencies
* xfun::rev_check

No problems found, still no other packages depends on this package
