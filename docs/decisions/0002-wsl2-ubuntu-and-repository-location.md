# 0002. WSL2 Ubuntu 24.04, repository on the Linux filesystem

* Status: accepted (Phase 0)
* Decision: develop in WSL2 **Ubuntu 24.04 LTS**, with the repository at
  `~/projects/AffinityLens` inside the Linux filesystem and a non-root `dev` user without sudo.
  From Windows the tree is reachable at `\\wsl.localhost\Ubuntu-24.04\home\dev\projects\AffinityLens`.
* Why: file I/O on `/mnt/c` is much slower and breaks file-watching and permissions; 24.04 is a
  long-term-support release with the widest binary-wheel compatibility (26.04 was judged too new
  to rely on for pinned ML wheels).
* Alternatives considered: native Windows (PyG and MMseqs2 friction); Ubuntu 22.04 (older);
  Docker-only (not required).
* Notes: WSL is capped at about half of system RAM by default. See STATUS.md, "Open issues".
