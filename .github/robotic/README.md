# Robotic network rules

These optional rules block known Anthropic networks, including crawlers and services.
They take effect only where you deploy them. GitHub repository access and GitHub's
own infrastructure remain unchanged. Unlisted networks can still reach your service.

[Robotic](https://github.com/LEXUGE/robotic) supplies the network data. See
[source.json](source.json) for the pinned commit, timestamp, ASNs and prefixes.
[ips.txt](ips.txt) contains the combined IPv4 and IPv6 ranges.

## Cloudflare

For a proxied site, create a WAF custom rule with the expression in
[rule-inline.txt](cloudflare/rule-inline.txt). Limit the expression to the intended
host with `(http.host eq "example.com") and (...)`, replacing `...` with the
entire expression. Without that condition the rule covers the whole zone.
Choose **Block**, deploy and verify requests in Security Events. Disable the
rule to roll back.

If you already manage an account IP list, use [rule.txt](cloudflare/rule.txt)
with a dedicated list named `anthropic_sources`. Import the headerless
[sources.csv](cloudflare/sources.csv) and remove withdrawn entries on refresh.
Both expressions use the source ASN for routed networks and explicit IPs for
crawler and service addresses.

## Linux hosts

Use nftables on a host that directly receives the client IP. The input filter
covers every port and protocol, including replies to outgoing connections.
It cannot see the original client behind a reverse proxy and does not filter
forwarded traffic. Keep console access for recovery.

Run from the repository root. Review the rules and check that the table
`inet block_anthropic` is free or belongs to this policy. Loading replaces it
for the entire host. Install once per host.

```sh
sudo nft --check --file .github/robotic/anthropic.nft
sudo nft --file .github/robotic/anthropic.nft
sudo nft list table inet block_anthropic
```

For persistence, install a root-owned copy in `/etc/nftables.d/` and make sure
your nftables configuration includes it after any reset. For rollback, remove
that persistent copy and its dedicated include, then run
`sudo nft delete table inet block_anthropic`. To restore a prior version,
load the previously reviewed file again.

## Check and refresh

With Python 3.10 or later, verify the exports offline from the repository root.

```sh
python3 .github/robotic/sync.py --check
```

To refresh, choose a [reviewed Robotic commit](https://github.com/LEXUGE/robotic/commits/main/)
and set `REVISION` to its full 40-character SHA. The updater downloads only
`data/anthropic.json`. It never applies rules.

```sh
python3 .github/robotic/sync.py --update "$REVISION"
python3 .github/robotic/sync.py --check
git diff -- .github/robotic/
```

Review additions and removals, commit the updated files and redeploy the selected
rule. Neither a commit nor a refresh changes live traffic.
