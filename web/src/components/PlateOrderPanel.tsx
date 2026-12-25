import React, { useState } from 'react';
import { Download, Grid3X3, ShieldCheck } from 'lucide-react';
import { seqcloneApi } from '../api/client';

interface Props {
  lang: 'zh' | 'en';
  batchRes: any | null;
}

export function PlateOrderPanel({ lang, batchRes }: Props) {
  const [plateFormat, setPlateFormat] = useState<96 | 384>(96);
  const [vendor, setVendor] = useState<'twist' | 'idt'>('twist');
  const [plateName, setPlateName] = useState('Plate_01');
  const [plateRes, setPlateRes] = useState<any | null>(null);
  const [vendorPreview, setVendorPreview] = useState<any | null>(null);
  const [oauthToken, setOauthToken] = useState('');
  const [err, setErr] = useState<string | null>(null);

  const generatePlate = async () => {
    setErr(null);
    try {
      setPlateRes(
        await seqcloneApi.orderPlate({
          plate_format: plateFormat,
          vendor,
          plate_name: plateName,
        }),
      );
    } catch (e: any) {
      setErr(e?.message || 'Plate generation failed');
    }
  };

  const runVendorPrecheck = async (dryRun: boolean) => {
    if (!plateRes) return;
    setErr(null);
    try {
      setVendorPreview(
        await seqcloneApi.vendorCheck({
          vendor,
          constructs: plateRes.wells.map((w: any) => ({ id: w.construct_id, sequence: w.sequence })),
          oauth_token: dryRun ? undefined : oauthToken,
          dry_run: dryRun,
        }),
      );
    } catch (e: any) {
      setErr(e?.message || 'Vendor check failed');
    }
  };

  const downloadFile = (name: string, content: string, mime = 'text/csv;charset=utf-8') => {
    const blob = new Blob([content], { type: mime });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = name;
    a.click();
    URL.revokeObjectURL(a.href);
  };

  const wellMap = new Map<string, any>();
  for (const w of plateRes?.wells ?? []) wellMap.set(w.well, w);
  const rows = plateFormat === 96 ? 'ABCDEFGH'.split('') : 'ABCDEFGHIJKLMNOP'.split('');
  const cols = Array.from({ length: plateFormat === 96 ? 12 : 24 }, (_, i) => i + 1);

  return (
    <div className="space-y-4">
      <div className="bg-white rounded-2xl border border-slate-200 p-4 space-y-3 shadow-2xs">
        <div className="flex flex-wrap items-center justify-between gap-2">
          <div className="flex items-center gap-2">
            <Grid3X3 className="w-4 h-4 text-sky-600" />
            <h2 className="text-sm font-bold text-slate-900">
              {lang === 'zh' ? '96 / 384 孔板排布 · Twist / IDT 官方 API 预检与下单 CSV' : '96/384 Plate Layout & Twist/IDT Order Engine'}
            </h2>
          </div>
          <div className="flex flex-wrap items-center gap-1.5 text-xs">
            <select value={plateFormat} onChange={(e) => setPlateFormat(Number(e.target.value) as 96 | 384)} className="px-2 py-1 rounded-lg border border-slate-200 bg-white">
              <option value={96}>96-Well Plate</option>
              <option value={384}>384-Well Plate</option>
            </select>
            <select value={vendor} onChange={(e) => setVendor(e.target.value as any)} className="px-2 py-1 rounded-lg border border-slate-200 bg-white">
              <option value="twist">Twist Bioscience CSV</option>
              <option value="idt">IDT eBlocks/gBlocks CSV</option>
            </select>
            <input value={plateName} onChange={(e) => setPlateName(e.target.value)} className="w-28 px-2 py-1 rounded-lg border border-slate-200" />
            <button
              data-testid="btn-build-plate"
              disabled={!batchRes}
              onClick={generatePlate}
              className="px-3 py-1 rounded-lg bg-slate-900 hover:bg-slate-800 text-white font-semibold disabled:opacity-40 cursor-pointer"
            >
              {lang === 'zh' ? '生成孔板与下单表' : 'Build Plate & CSV'}
            </button>
          </div>
        </div>
        {!batchRes && (
          <p className="text-xs text-slate-500">
            {lang === 'zh' ? '请先在「96/384 批量克隆」标签页完成至少 1 批序列组装。' : 'Run Batch Cloning first to populate the plate.'}
          </p>
        )}
        {err && <p className="text-xs text-rose-600 font-semibold">{err}</p>}
      </div>

      {plateRes && (
        <div className="bg-white rounded-2xl border border-slate-200 p-4 space-y-3 shadow-2xs">
          <div className="flex flex-wrap items-center justify-between gap-2 text-xs">
            <div className="flex items-center gap-2">
              <span className="px-2 py-0.5 rounded-full bg-emerald-50 text-emerald-800 border border-emerald-200 font-bold">
                STANDARD: {plateRes.tier_counts.STANDARD}
              </span>
              <span className="px-2 py-0.5 rounded-full bg-amber-50 text-amber-800 border border-amber-200 font-bold">
                COMPLEX: {plateRes.tier_counts.COMPLEX}
              </span>
              <span className="px-2 py-0.5 rounded-full bg-rose-50 text-rose-800 border border-rose-200 font-bold">
                RISK: {plateRes.tier_counts.NOT_ACCEPTED_RISK}
              </span>
              {plateRes.rejected_count > 0 && (
                <span className="px-2 py-0.5 rounded-full bg-rose-600 text-white font-bold">
                  {lang === 'zh' ? `已拦截未入板: ${plateRes.rejected_count}` : `Rejected: ${plateRes.rejected_count}`}
                </span>
              )}
            </div>
            <div className="flex items-center gap-1.5">
              <button
                onClick={() => downloadFile(`${plateRes.plate_name}_${plateRes.vendor}.csv`, plateRes.order_csv)}
                className="inline-flex items-center gap-1 px-2.5 py-1 rounded-lg bg-slate-900 text-white font-semibold cursor-pointer"
              >
                <Download className="w-3.5 h-3.5" /> {plateRes.vendor.toUpperCase()} CSV
              </button>
              <button
                onClick={() =>
                  downloadFile(
                    `${plateRes.plate_name}_assaylink_map.json`,
                    JSON.stringify(plateRes.assaylink_plate_map, null, 2),
                    'application/json',
                  )
                }
                className="inline-flex items-center gap-1 px-2.5 py-1 rounded-lg border border-slate-200 font-semibold cursor-pointer"
              >
                <Download className="w-3.5 h-3.5" /> Plate Map JSON
              </button>
            </div>
          </div>

          {plateRes.rejected && plateRes.rejected.length > 0 && (
            <div className="p-2.5 rounded-xl bg-rose-50 border border-rose-200 text-xs text-rose-900 space-y-1">
              <div className="font-bold">
                {lang === 'zh'
                  ? `严格门禁已拦截 ${plateRes.rejected.length} 个不合规构体（未写入下单 CSV）：`
                  : `Strict mode rejected ${plateRes.rejected.length} construct(s) from plate & order CSV:`}
              </div>
              <ul className="list-disc pl-4 space-y-0.5 text-[11px]">
                {plateRes.rejected.slice(0, 12).map((r: any, i: number) => (
                  <li key={i}>
                    <span className="font-mono font-semibold">{r.construct_id}</span> — {r.reason}
                  </li>
                ))}
              </ul>
            </div>
          )}

          {/* Interactive 96 / 384 Plate Grid */}
          <div className="overflow-x-auto">
            <table className="border-collapse text-[10px]">
              <thead>
                <tr>
                  <th className="p-1 text-slate-400"></th>
                  {cols.map((c) => (
                    <th key={c} className="p-1 text-center font-mono text-slate-500">
                      {c}
                    </th>
                  ))}
                </tr>
              </thead>
              <tbody>
                {rows.map((r) => (
                  <tr key={r}>
                    <td className="p-1 font-mono font-bold text-slate-500">{r}</td>
                    {cols.map((c) => {
                      const wid = `${r}${c}`;
                      const w = wellMap.get(wid);
                      const bg = !w
                        ? 'bg-slate-100 border-slate-200'
                        : w.complexity.tier === 'STANDARD'
                        ? 'bg-emerald-500 border-emerald-600 text-white'
                        : w.complexity.tier === 'COMPLEX'
                        ? 'bg-amber-400 border-amber-500 text-slate-900'
                        : 'bg-rose-500 border-rose-600 text-white';
                      return (
                        <td key={wid} className="p-0.5">
                          <div
                            title={w ? `${wid}: ${w.construct_id} (${w.sequence_bp} bp · ${w.complexity.tier})` : `${wid}: empty`}
                            className={`w-6 h-6 rounded-full border flex items-center justify-center font-mono text-[8.5px] font-bold ${bg}`}
                          >
                            {w ? w.well : ''}
                          </div>
                        </td>
                      );
                    })}
                  </tr>
                ))}
              </tbody>
            </table>
          </div>

          {/* Optional User-Owned OAuth Token Twist/IDT Official API Pre-Check */}
          <div className="pt-2 border-t border-slate-200 flex flex-wrap items-center gap-2 text-xs">
            <ShieldCheck className="w-4 h-4 text-emerald-600 shrink-0" />
            <input
              type="password"
              autoComplete="off"
              value={oauthToken}
              onChange={(e) => setOauthToken(e.target.value)}
              placeholder={lang === 'zh' ? '可选：输入您自己的 Twist/IDT OAuth Token（绝不落盘）' : 'Optional: your Twist/IDT OAuth token (never stored)'}
              className="flex-1 min-w-[220px] px-2.5 py-1 rounded-lg border border-slate-200 text-xs"
            />
            <button
              onClick={() => void runVendorPrecheck(true)}
              className="px-2.5 py-1 rounded-lg border border-slate-200 hover:bg-slate-50 font-semibold cursor-pointer"
            >
              {lang === 'zh' ? '生成 API Dry-Run 载荷' : 'API Dry-Run'}
            </button>
            <button
              disabled={!oauthToken.trim()}
              onClick={() => void runVendorPrecheck(false)}
              className="px-2.5 py-1 rounded-lg bg-sky-600 text-white font-semibold disabled:opacity-40 cursor-pointer"
            >
              {lang === 'zh' ? '直连官方 API 预检' : 'Live OAuth Pre-Check'}
            </button>
          </div>

          {vendorPreview && (
            <pre className="p-2.5 rounded-xl bg-slate-900 text-sky-100 text-[10.5px] max-h-40 overflow-auto">
              {JSON.stringify(vendorPreview, null, 2)}
            </pre>
          )}
        </div>
      )}
    </div>
  );
}
