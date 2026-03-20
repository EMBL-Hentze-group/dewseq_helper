#!/bin/bash
set -e

# source: https://buildsoftwaresystems.com/post/sync-linux-devcontainer-user-with-host/
# Remove existing regular users if present
getent passwd \
  | awk -F: '($3 >= 1000) && ($1 != "nobody") {print $1}' \
  | xargs -r -n 1 userdel -r
    
# Add host user (gracefully skip if root)
if [ "${USERNAME}" != "root" ]; then 
  groupadd --gid 1000 ${USERNAME} || true 
  useradd -s /bin/bash -m -u 1000 -g 1000 ${USERNAME} 
  mkdir -p /etc/sudoers.d/ 
  echo "${USERNAME} ALL=(ALL) NOPASSWD: ALL" > /etc/sudoers.d/${USERNAME} 
  chmod 0440 /etc/sudoers.d/${USERNAME}
fi
