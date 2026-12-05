while true; do st="$(head -1 "$EA1_KA_DATA/FETCH_STATE")"; case "$st" in STOPPED*|DONE*) exit 0;; esac; sleep 1; done
