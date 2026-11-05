def _scan_frames(infile):
    """Stream the dump; return [[step, start_byte, end_byte], ...] in file order."""
    frames, pos, want_step = [], 0, False
    with open(infile, "rb") as f:
        for line in iter(f.readline, b""):
            if want_step:
                frames[-1][0] = int(line)
                want_step = False
            elif line.startswith(b"ITEM: TIMESTEP"):
                if frames:
                    frames[-1][2] = pos
                frames.append([None, pos, None])
                want_step = True
            pos += len(line)
    if frames:
        frames[-1][2] = pos
    return frames


def cut_dump(infile, outfile, start_step=0, dedupe=False):
    """Write only frames with step >= start_step (and, if dedupe, keep the LAST
    occurrence of each step, ascending). Low memory: one frame at a time."""
    frames = [fr for fr in _scan_frames(infile) if fr[0] >= start_step]
    if dedupe:
        last = {}
        for step, s, e in frames:
            last[step] = (s, e)
        spans = [last[k] for k in sorted(last)]
    else:
        spans = [(s, e) for _, s, e in frames]
    tmp = outfile + ".tmp"
    with open(infile, "rb") as fin, open(tmp, "wb") as fout:
        for s, e in spans:
            fin.seek(s)
            fout.write(fin.read(e - s))
    os.replace(tmp, outfile)
    return len(spans)


def load_trajectory(dump, data, cation_sel, anion_sel, dedupe=False, start_step=0, dt_ps=1.0):
    traj = dump
    if dedupe or start_step > 0:
        tag = f".s{start_step}" + (".dd" if dedupe else "")
        cut = str(Path(dump).with_suffix("")) + tag + ".lammpstrj"
        if not (os.path.exists(cut) and os.path.getmtime(cut) >= os.path.getmtime(dump)):
            print(f"Writing trimmed dump (step >= {start_step}, dedupe={dedupe}) -> {cut} ...")
            n = cut_dump(dump, cut, start_step, dedupe)
            print(f"  kept {n} frames")
        traj = cut

    u = mda.Universe(data, traj, topology_format="DATA", format="LAMMPSDUMP", dt=dt_ps)

    cations = u.select_atoms(cation_sel)
    anions = u.select_atoms(anion_sel)
    if len(cations) == 0 or len(anions) == 0:
        raise SystemExit(
            f"Selection matched no atoms (cation: {len(cations)}, anion: {len(anions)}). "
            f"Check --cation-sel/--anion-sel -- if your data file uses numeric types "
            f"rather than type labels, try e.g. --cation-sel 'type 9'."
        )
    print(f"Using {len(u.trajectory)} frames from step {u.trajectory[0].data.get('step', '?')} "
          f"onward ({len(cations)} cations, {len(anions)} anions)")
    return u, cations, anions