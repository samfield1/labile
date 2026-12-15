#!/bin/bash
# Driver on the workstation for the EC2 build box. Nothing heavy runs locally.
#   ./launch.sh up      launch the instance (self-terminates after 5 h), wait for ssh
#   ./launch.sh push    copy setup.sh, build.sh, labile_ext.cpp (repo files only)
#   ./launch.sh setup   run setup.sh (toolchain, boost, zlib, rdkit source) in the background
#   ./launch.sh build   run build.sh in the background
#   ./launch.sh log     tail the remote log
#   ./launch.sh pull    copy the artifacts into app/src/vendor/rdkit
#   ./launch.sh down    terminate the instance and print its state
# The private key is only passed to ssh/scp with -i; its contents are never read or copied.
set -euo pipefail
export AWS_PROFILE=SAM-scripps AWS_REGION=us-west-2 AWS_DEFAULT_REGION=us-west-2
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
STATE=${LABILE_RDKIT_STATE:-/tmp/labile-rdkit-instance}
KEY=~/.ssh/lobile-overnight.pem
SSH="ssh -i $KEY -o StrictHostKeyChecking=no -o ConnectTimeout=10 ec2-user@"
cmd=${1:-}
case $cmd in
up)
  UD=$(mktemp); printf '#!/bin/bash\nshutdown -h +300\n' > "$UD"
  ID=$(aws ec2 run-instances --image-id ami-07d0e20047e0bdffe --instance-type m8azn.6xlarge \
    --key-name lobile-overnight --instance-initiated-shutdown-behavior terminate \
    --block-device-mappings 'DeviceName=/dev/xvda,Ebs={VolumeSize=80,VolumeType=gp3,DeleteOnTermination=true}' \
    --network-interfaces 'AssociatePublicIpAddress=true,DeviceIndex=0,SubnetId=subnet-0e1bdfbc00c6b98d6,Groups=sg-06dd7a63b0a1ebc03' \
    --user-data "file://$UD" --tag-specifications 'ResourceType=instance,Tags=[{Key=Name,Value=labile-rdkit-wasm}]' \
    --query 'Instances[0].InstanceId' --output text)
  echo "$ID" > "$STATE.id"; echo "instance $ID"
  aws ec2 wait instance-running --instance-ids "$ID"
  IP=$(aws ec2 describe-instances --instance-ids "$ID" --query 'Reservations[0].Instances[0].PublicIpAddress' --output text)
  echo "$IP" > "$STATE.ip"; echo "ip $IP"
  until $SSH$IP true 2>/dev/null; do sleep 5; done; echo "ssh up" ;;
push)
  IP=$(cat "$STATE.ip")
  $SSH$IP 'mkdir -p ~/rdkit-wasm'
  scp -i $KEY -o StrictHostKeyChecking=no "$HERE/setup.sh" "$HERE/build.sh" "$HERE/labile_ext.cpp" "$HERE/smoke.mjs" ec2-user@$IP:rdkit-wasm/ ;;
setup) IP=$(cat "$STATE.ip"); $SSH$IP 'cd ~/rdkit-wasm && nohup bash setup.sh > ~/setup.log 2>&1 &' ;;
build) IP=$(cat "$STATE.ip"); $SSH$IP 'cd ~/rdkit-wasm && nohup bash build.sh > ~/build.log 2>&1 &' ;;
log)   IP=$(cat "$STATE.ip"); $SSH$IP "tail -n ${2:-30} ~/${3:-build}.log" ;;
pull)
  IP=$(cat "$STATE.ip"); mkdir -p "$ROOT/app/src/vendor/rdkit"
  scp -i $KEY -o StrictHostKeyChecking=no ec2-user@$IP:out/RDKit_minimal.mjs ec2-user@$IP:out/RDKit_minimal.wasm "$ROOT/app/src/vendor/rdkit/"
  scp -i $KEY -o StrictHostKeyChecking=no ec2-user@$IP:out/RDKit_minimal.d.mts "$ROOT/app/src/vendor/rdkit/" || true ;;
down)
  ID=$(cat "$STATE.id"); aws ec2 terminate-instances --instance-ids "$ID" --query 'TerminatingInstances[0].CurrentState.Name' --output text ;;
*) sed -n 2,12p "$0" ;;
esac
