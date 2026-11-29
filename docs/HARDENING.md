# Security incident (Nov 2026) and hardened setup

## 1. What happened

The init doc ran the front-end as a service: `gilbert.service` -> `npm run start` -> `vite --mode production`.
That is the **Vite dev server**, listening on 0.0.0.0:5173 and reachable through nginx. Vite 4.x dev servers
have well-known holes (arbitrary file read via `/@fs/...`, and remote command execution through crafted
`/@id/__vite-browser-external:...` URLs). Internet scanners found it.

Evidence in the nginx access logs (Nov 19-28, 2026; no earlier logs exist):

* 283 exploit requests from 58 IPs (`/@id/__vite-browser-external:` + `child_process.execSync`), 133 answered 200.
* Follow-up requests `GET /@id/__v?v=N` / `GET /?v=1` returned 35-36 bytes (the size of `id` output:
  `uid=1001(gilbert) gid=1001(gilbert)`) or 2-7 KB (command output) -> the commands ran as user `gilbert`.
* Payloads download and run: `http://212.83.162.37/bottom-be.png`, `.../bottom-ne.png`,
  `http://64.178.113.197:666/xmrigCCall/MySvcice.sh` (cryptominer dropper).
* **2026-11-23 17:35:35 UTC**, from 94.26.249.64: an exploit request (in-process variant) matches the creation
  time of `/tmp/.lu1`, `/tmp/.lu2`, `/tmp/.fix.sh` (emptied, mode 000), owned by `gilbert`. `/tmp/.v33.cjs` is also not ours.
* ~95 probes for `/@fs/proc/self/environ`, `/@fs/.env`: they try to read the process environment (API keys).
* Everything else in the logs is routine internet noise (WordPress/PHP/.env/.git scans) answered with 404 or the SPA index.

Treat everything user `gilbert` could read as exposed: `gilbert.env` (API keys), SSH/deploy keys in `~/.ssh`,
the code, the data, and the instance-role credentials (IMDS) if any are attached.

## 2. Investigate (do not execute anything you find)

```bash
# files the attacker left; inspect, don't run
file /tmp/.lu1 /tmp/.lu2 /tmp/.v33.cjs; sha256sum /tmp/.lu1 /tmp/.lu2 /tmp/.v33.cjs
head -c 600 /tmp/.lu1; echo; head -c 800 /tmp/.v33.cjs
mkdir -p /root/evidence && cp -a /tmp/.lu1 /tmp/.lu2 /tmp/.fix.sh /tmp/.v33.cjs /tmp/node-jiti /root/evidence/

# what ran as gilbert (auditd is running)
ausearch -ua gilbert -ts 11/23/2026 17:30:00 -te 11/23/2026 18:30:00 -i | grep -E "EXECVE|SYSCALL" | head -80
ausearch -ua gilbert -ts 11/19/2026 -i -m EXECVE | grep -E "curl|wget|base64|chmod|sh -c|python|node" | head -80

# persistence
crontab -u gilbert -l; ls -la /etc/cron.* /var/spool/cron /var/spool/at 2>/dev/null; atq
cat ~gilbert/.ssh/authorized_keys; ls -la ~gilbert/.ssh ~gilbert/.config ~gilbert/.local/bin
grep -n -E "wget|curl|base64|chmod|nohup|xmrig" ~gilbert/.bash_history
find / -xdev \( -user gilbert -o -newermt 2026-11-19 \) -type f -newermt 2026-11-19 \
     -not -path "/proc/*" -not -path "/home/gilbert/.cache/*" -not -path "/gilbert/data/*" -not -path "*/node_modules/*" 2>/dev/null | head -100
systemctl list-unit-files | grep enabled; ls -la /etc/systemd/system ~gilbert/.config/systemd 2>/dev/null

# did anyone use the instance role / what can it do
curl -s -m 2 http://169.254.169.254/latest/meta-data/iam/security-credentials/ || echo "no IMDSv1 / no role"
```

Also check CloudTrail for unfamiliar API calls, and the OpenAI/Anthropic usage pages for unusual days.

**Rebuild or clean?** Rebuilding the instance from the init doc (with section 3) is the safe choice: the logs can't
show what happened after commands ran, and `gilbert` could have changed anything it owns. The data (`/gilbert/data`) can
be re-downloaded from Hugging Face (init doc) or copied after checking it; do not copy executables or `~/.ssh`/`~/.config`.

## 3. Hardened setup (changes to the init doc)

1. **No front-end service.** Delete the whole `gilbert.service` section and the `systemctl enable --now gilbert`
   line (do not just comment out the service while leaving the unit file on disk: `systemctl disable --now gilbert &&
   rm /etc/systemd/system/gilbert.service && systemctl daemon-reload`). nginx serves the files from
   `/gilbert/code/gilbert/dist` (after `npm run build`); no Node process runs in production.
2. **Security group:** inbound 80/443 from anywhere; 22 only from your IP (or use SSM Session Manager,
   the agent is already installed, and close 22). Nothing else (not 5001, 5002, 5173).
3. **Listen on localhost only.** nginx `listen 127.0.0.1:5001;` in `gilbertAPI.conf`; uWSGI
   `socket = 127.0.0.1:5002` (already done in `region-narration.gilbert.ini`). Check with `ss -ltnp`: only nginx on 80/443 and sshd on 22 may
   listen on 0.0.0.0.
4. **IMDSv2 only** (so a code-execution bug cannot trivially fetch instance credentials):
   `aws ec2 modify-instance-metadata-options --instance-id <id> --http-tokens required --http-put-response-hop-limit 1`
   Attach no instance role unless needed, and keep it minimal.
5. **Secrets.** `chown root:root /home/gilbert/gilbert.env; chmod 600` (systemd reads `EnvironmentFile` as root, the service
   user needs no read access). Use a dedicated Anthropic API key with a monthly spend limit; revoke old ones. Do not put AWS
   keys on the box. Make the GitHub deploy keys read-only. Never share the init doc with real keys in it.
6. **Run the API in a sandbox** (add to `[Service]` of `gilbertAPI.service`, then `systemctl daemon-reload && systemctl restart gilbertAPI`;
   adjust `ReadWritePaths` to your log directory and test):
   ```
   NoNewPrivileges=true
   PrivateTmp=true
   ProtectSystem=strict
   ProtectHome=read-only
   ReadWritePaths=/gilbert/data/gilbertAPI/pubmed_summary/logs
   ProtectKernelTunables=true
   ProtectControlGroups=true
   RestrictSUIDSGID=true
   CapabilityBoundingSet=
   ```
7. **nginx** (`/etc/nginx/conf.d/gilbert.conf`; zones go at `http` level, i.e. top of the file outside `server`):
   ```
   limit_req_zone $binary_remote_addr zone=api:10m      rate=300r/m;
   limit_req_zone $binary_remote_addr zone=summary:10m  rate=30r/m;
   server_tokens off;

   server {
       listen 80;  # certbot adds 443
       server_name gilbertmap.org www.gilbertmap.org;
       client_max_body_size 1m;                       # queries are < 100 KB

       root /gilbert/code/gilbert/dist;
       index index.html;

       # scanners: drop dotfiles, dev-server paths, php/wordpress, mcp probes without answering
       location ~ ^/(\.|@|wp-|xmlrpc|boaform|geoserver|mcp|sse|_nuxt|.*\.php$) { return 444; }

       location / { try_files $uri $uri/ /index.html; }

       location /api/ {
           limit_req zone=api burst=100 nodelay;
           proxy_pass http://127.0.0.1:5001/;
           proxy_set_header Host $host;
           proxy_set_header X-Real-IP $remote_addr;
       }
       location /api/pubmedSummary/ {                 # the paid endpoint
           limit_req zone=summary burst=20 nodelay;
           limit_req_status 429;
           proxy_pass http://127.0.0.1:5001/pubmedSummary/;
           proxy_set_header Host $host;
           proxy_set_header X-Real-IP $remote_addr;
       }
   }
   ```
   (Test: `nginx -t && systemctl reload nginx`. If real users hit 429s, raise the burst.)
8. **Updates and logs.** `dnf install dnf-automatic` and enable the timer; keep access logs for at least 90 days
   (`rotate 90` in logrotate) and copy them off the box occasionally; they are the only forensic record.
9. **AWS account.** Use an IAM user/role with least privilege instead of root access keys; add a billing alarm.

## 4. Developing and testing new code

The dev server is for your own machine only. `vite.config.js` now binds to 127.0.0.1.

* **On your laptop (recommended):** `npm run dev`, with `VITE_API_URL=https://www.gilbertmap.org` in `.env.local`
  to use the production API (CORS is open), or run `gilbertAPI` locally.
* **On the server, if you must:** run it by hand, never as a service, and reach it through an SSH tunnel:
  `ssh -L 5173:localhost:5173 gilbert@<host>`, then on the server `npm run dev` and open http://localhost:5173 locally.
  Stop it when done. A tunnel needs no open port, so the dev server is never visible from the internet.
* Upgrading Vite (4.5 -> current) removes the known dev-server holes, but that is a major upgrade that is separate from this work;
  the point of the setup above is that nothing depends on the dev server being safe.
