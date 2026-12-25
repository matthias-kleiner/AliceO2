<!-- doxy
\page refTPCcalibrationIDC IDC Calibration
/doxy -->

# IDCs

Brief instruction on how to run the `IDC` workflow on the FLPs and the aggregator node and how to run it on a local machine using simulated digits as input.

#### Definition of `IDC`s:
`IDC`: $ I(r,\phi,t) $ \
`IDC0`: $I_0(r,\phi) = \langle I(r,\phi,t) \rangle _{t=1000\text{ TFs}}$ \
`IDC1`: $I_1(t) = \langle I(r,\phi,t) / I_0(r,\phi) \rangle _{r,\phi}$ \
`IDCDelta`: $ \Delta I(r,\phi,t) = I(r,\phi,t) / \left[ I_0(r,\phi) \cdot I_1(t) \right] $

# IDC Workflow (FLPs and aggregator)
## FLPs

The `IDC`s are integrated on the CRUs and converted to a `std::vector<float>` using the `o2-tpc-idc-to-vector` workflow.
The `o2-tpc-idc-flp` workflow buffers the `IDC`s and sends them to an aggregator, which performs the factorization of the `IDC`s for a given calibration interval and creates the TPC scalers from the `IDC1` and the mean `IDC0`. The factorized `IDC`s (`IDC0`, `IDC1`, `IDCDelta`) and the TPC scalers can then be stored in the CCDB.

#### Buffering of the `IDC`s on the FLPs
The `IDC`s of several TFs are buffered to reduce the number of messages which are sent to the aggregator. The buffers have fixed boundaries (TF 1 to n, n+1 to 2n, ...), which are the same for all FLPs. Lost data are filled with -1. The same number of TFs has to be set for the `o2-tpc-idc-distribute` and `o2-tpc-idc-factorize` workflows. Parallelisation can be achieved by splitting the CRUs on an FLP to several devices using `--lanes`. Time lanes (`--time-lanes`) can only be used without buffering:

```bash
o2-tpc-idc-flp       \
--crus ${crus}       \ # expected CRUs
--lanes 1            \ # number of devices to which the CRUs of the FLP are split
--n-TFs-buffer 100   \ # number of TFs which are buffered
```

#### Output proxy
Sending the `IDC`s from the FLPs to the aggregator node:

```bash
loc="'downstream:TPC/IDCGROUPA;downstream:TPC/IDCGROUPC'" # output address for `IDC`s

o2-dpl-output-proxy                                                                                        \
--channel-config "name=downstream,method=connect,address=tcp://localhost:30453,type=push,transport=zeromq" \
--dataspec ${loc} -b
```

## Aggregator

On the aggregator node the `IDC`s from the FLPs are received by an input proxy and aggregated until data from all defined CRUs have been received. After the `IDC`s for a given number of TFs are received, the factorization of the `IDC`s, the averaging/grouping of the factorized `IDCDelta` and the creation of the TPC scalers is performed. The factorized `IDC`s, the grouping parameters and the TPC scalers can be stored in the CCDB using the `o2-calibration-ccdb-populator-workflow` workflow.

#### Set global parameters for the workflow:
```bash
crus="0-359"                # expect data from all CRUs from FLPs
lanes=2                     # number of parallel devices for the factorization (min. 2 devices should be used)
nTFs=1000                   # number of TFs which will be used for the factorization
nBuffer=100                 # number of TFs which are buffered on the FLPs (--n-TFs-buffer of o2-tpc-idc-flp)
url="http://localhost:8080" # CCDB URI: for local CCDB or use "http://ccdb-test.cern.ch:8080"
```

#### Input proxy
Receiving the `IDC`s from the FLPs:

```bash
# input adresses for `IDC`s
loc="A:TPC/IDCGROUPA;A:TPC/IDCGROUPC"

# running the input proxy
o2-dpl-raw-proxy  \
--dataspec ${loc} \
--channel-config "name=readout-proxy,type=pull,method=bind,address=tcp://localhost:30453,rateLogging=1,transport=zeromq"
```


#### Distribute received `IDC`s from proxy
Receiving the `IDC`s from the proxy and distribute them to the `o2-tpc-idc-factorize` workflow for factorization according to the number of specified lanes (also perform checks if some data is dropped. In case data is droped, empty dummy data is send):

```bash
o2-tpc-idc-distribute  \
--crus=${crus}         \ # expected CRUs
--timeframes ${nTFs}   \ # number of TFs which will be send to one factorization device
--n-TFs-buffer ${nBuffer} \ # number of TFs which are buffered on the FLPs
--output-lanes ${lanes}  # number of output lanes for parallelisation of factorisation
```

#### Factorization of `IDC`s
Perform the factorization of the `IDC`s i.e. convert the `IDC`s to `IDC0`, `IDC1`, `IDCDelta` and perform the averaging/grouping and compression of `IDCDelta`. The grouping parameters can be set with e.g. `--groupPads "..." --groupRows "..."`. A dedicated grouping at the edge of the sectors can be set via e.g. `--configKeyValues 'TPCIDCGroupParam.groupPadsSectorEdges=32211'`.

```bash
o2-tpc-idc-factorize                \
--crus=${crus}                      \ # expected CRUs
--timeframes ${nTFs}                \ # number of TFs which were send from o2-tpc-idc-distribute
--n-TFs-buffer ${nBuffer}           \ # number of TFs which are buffered on the FLPs
--input-lanes ${lanes}              \ # number of lanes which were defined in o2-tpc-idc-distribute
--groupPads "5,6,7,8,4,5,6,8,10,13" \ # number of pads in pad direction which are grouped
--groupRows "2,2,2,3,3,3,2,2,2,2"   \ # number of pads in row direction which are grouped
--nthreads-grouping 8               \ # number of threads used for the grouping
--nthreads-IDC-factorization 8      \ # number of threads used for the factorization
--enablePadStatusMap true           \ # perform outlier filtering using the `IDC0`
--enable-CCDB-output true           \ # enable creation/sending of CCDB output + grouping of `IDCDelta`
--sendOutputScaler true             \ # send `IDC1` and the mean `IDC0` to the `o2-tpc-idc-scaler`
```

#### TPC scalers
Receive `IDC1` and the mean `IDC0` from the `o2-tpc-idc-factorize` and create the TPC scalers:

```bash
o2-tpc-idc-scaler       \
--inputLanes ${lanes}   \ # number of lanes which were defined in `o2-tpc-idc-distribute`
--tpcScalerLengthS 300  \ # length of the TPC scalers in seconds
```

### Summary
All the steps which have to be called (on a local machine):

#### Send raw data

```bash
# FLPs
crus="0-359"
loc="'downstream:TPC/IDCGROUPC;downstream:TPC/IDCGROUPA'"

pathToRawData="/../path/to/data/"

o2-raw-tf-reader-workflow         \
--input-data ${pathToRawData}     \
--shm-segment-size $((8<<30))     \
| o2-tpc-idc-to-vector            \
--crus ${crus}                    \
| o2-tpc-idc-flp                  \
--crus ${crus}                    \
--lanes 1                         \
| o2-dpl-output-proxy --channel-config "name=downstream,method=connect,address=tcp://localhost:30453,type=push,transport=zeromq" --dataspec ${loc} -b
```

#### Receive raw data

```bash
# define global parameters for the work flow
crus="0-359" # expect data from all CRUs from FLPs
lanes=2      # number of parallel devices for the factorization (min. 2 devices should be used)
nTFs=1000    # number of TFs which will be used for the factorization

# input adresses for `IDC`s
loc="A:TPC/IDCGROUPA;A:TPC/IDCGROUPC"

# shm size
ARGS_ALL="--shm-segment-size 50000000000"

# proxy settings
configProxy="name=readout-proxy,type=pull,method=bind,address=tcp://localhost:30453,rateLogging=1,transport=zeromq"

o2-dpl-raw-proxy ${ARGS_ALL}        \
--dataspec ${loc}                   \
--channel-config "${configProxy}"   \
| o2-tpc-idc-distribute ${ARGS_ALL} \
--crus=${crus}                      \
--timeframes ${nTFs}                \
--output-lanes ${lanes}             \
| o2-tpc-idc-factorize ${ARGS_ALL}  \
--crus=${crus}                      \
--timeframes ${nTFs}                \
--input-lanes ${lanes}              \
--nthreads-grouping 8               \
--nthreads-IDC-factorization 8      \
--enablePadStatusMap true           \
--enable-CCDB-output true           \
--sendOutputScaler true             \
--configKeyValues 'TPCIDCGroupParam.groupPadsSectorEdges=32211' \
| o2-tpc-idc-scaler ${ARGS_ALL}     \
--inputLanes ${lanes}               \
| o2-calibration-ccdb-populator-workflow --ccdb-path ccdb-test.cern.ch:8080 \
-b
```

# IDC Workflow using simulated digits
One can also use simulated raw digits as input or use the `o2-tpc-idc-test-generator` workflow to generate random `IDC`s or load `IDC`s from an input file (and perform some randomization on it).

### Simulate the input
Run a `o2-sim` simulation, create the digits and the raw digits (e.g.):

```bash
# running o2-sim
o2-sim -g pythia8pp -n 600 -m TPC [ PIPE ITS ]

# producing tpc digits for 5MHz interaction rate
o2-sim-digitizer-workflow -b -q —onlyDet TPC --disable-mc --TPCuseCCDB --shm-segment-size $((8<<35)) --interactionRate 5000000

# to create raw data
o2-tpc-digits-to-rawzs -i tpcdigits.root -o raw/TPC
```

Start the following workflows to perform the factorization of the `IDC`s, the grouping of the `IDCDelta`, the creation of the TPC scalers and writing the output to the CCDB and to local files:

```bash
shm="50000000000"
nTFs=1  # consider only the first TF
nLoop=1 # number of loops over the data

o2-raw-file-reader-workflow --detect-tf0 --shm-segment-size ${shm} --input-conf raw/TPC/tpcraw.cfg --loop ${nLoop} --max-tf 0 \
| o2-tpc-reco-workflow --input-type zsraw --output-type digits,disable-writer \
| o2-tpc-idc-integrate              \
| o2-tpc-idc-flp                    \
--lanes 1                           \
| o2-tpc-idc-distribute             \
--timeframes ${nTFs}                \
--condition-tf-per-query -1         \
--send-precise-timestamp true       \
| o2-tpc-idc-factorize              \
--timeframes ${nTFs}                \
--nthreads-grouping 4               \
--configKeyValues 'TPCIDCGroupParam.groupPadsSectorEdges=32211' \
--dump-IDCs true                    \
--dump-IDCDelta                     \
--enable-CCDB-output true           \
--sendOutputScaler true             \
| o2-tpc-idc-scaler                 \
-b
```

# IDC generator Workflow

One can also generate `IDC`s as input for the `o2-tpc-idc-flp` workflow using the `o2-tpc-idc-test-generator` workflow.
The `IDC`s can be generated randomly from a gaussian distribution or one can load `IDC`s from a `IDCGroup.root` file (`--load-from-file true`) created from a simulation etc. The `o2-tpc-idc-flp` workflow writes such files (`o2-tpc-idc-flp --dump-idcs-flp true`): one file `IDCs_<lane>_tf_<tf>.root` for each TF. One of them, which has to contain all CRUs, has to be renamed to `IDCGroup.root`.
The number of orbits per TF can be set with `--configKeyValues "HBFUtils.nHBFPerTF=32"` (default 128). For 32 orbits per TF the number of TFs and the number of buffered TFs have to be four times larger to get the same length of the aggregation interval.

``` bash
nTFs=1000 # number of TFs to generate

o2-tpc-idc-test-generator           \
--dropTFsRandom 20                  \ # randomly drop every n-Th TF
--delay true                        \
--load-from-file true               \
--timeframes ${nTFs}                \
| o2-tpc-idc-flp                    \
--lanes 1                           \
--severity warning                  \
| o2-tpc-idc-distribute             \
--timeframes ${nTFs}                \
--condition-tf-per-query -1         \
--send-precise-timestamp true       \
--severity warning                  \
| o2-tpc-idc-factorize              \
--timeframes ${nTFs}                \
--nthreads-grouping 1               \
--configKeyValues 'TPCIDCGroupParam.groupPadsSectorEdges=32211' \
--enable-CCDB-output true           \
--sendOutputScaler true             \
| o2-tpc-idc-scaler                 \
-b
```
