import React, { useEffect, useState } from 'react';
import { Dna, GitBranch, Globe, Grid3X3, Layers, ShieldCheck } from 'lucide-react';
import { seqcloneApi } from '../api/client';
import { MsaCanvasViewer } from './MsaCanvasViewer';
import { AntibodyPhyloPanel } from './AntibodyPhyloPanel';
import { BatchCloningPanel } from './BatchCloningPanel';
import { PlateOrderPanel } from './PlateOrderPanel';

type Tab = 'msa' | 'antibody' | 'cloning' | 'plate';

export function SeqCloneApp() {
  const [lang, setLang] = useState<'zh' | 'en'>('zh');
  const [tab, setTab] = useState<Tab>('msa');
  const [msaText, setMsaText] = useState('');
  const [msaData, setMsaData] = useState<any | null>(null);
  const [batchRes, setBatchRes] = useState<any | null>(null);
  const [relayFasta, setRelayFasta] = useState<{ text: string; vectorId: string; host: string; nonce: number } | null>(null);
  const [wetlabText, setWetlabText] = useState('');
  const [wetlabOverlay, setWetlabOverlay] = useState<any | null>(null);
  const [catalog, setCatalog] = useState<any | null>(null);
  const [initErr, setInitErr] = useState<string | null>(null);

  useEffect(() => {
    const ac = new AbortController();
    seqcloneApi
      .getCatalog(ac.signal)
      .then(setCatalog)
      .catch(() => {});
    seqcloneApi
      .getSample('sample_msa_vhh.fasta', ac.signal)
      .then((txt) => {
        setMsaText(txt);
        return seqcloneApi.analyzeMsa({ text: txt }, ac.signal);
      })
      .then((res) => {
        setMsaData(res);
        setInitErr(null);
      })
      .catch((e) => {
        if (e?.name !== 'AbortError') setInitErr(e?.message || 'Failed to load default VHH sample');
      });
    return () => ac.abort();
  }, []);

  return (
    <div className="min-h-screen flex flex-col" style={{ background: 'var(--sc-bg-app)', color: 'var(--sc-ink-primary)' }}>
      <header
        className="h-14 border-b px-5 flex items-center justify-between sticky top-0 z-30 backdrop-blur-md"
        style={{ background: 'var(--sc-bg-chrome)', borderColor: 'var(--sc-border-hairline)' }}
      >
        <div className="flex items-center gap-4">
          <div className="flex items-center gap-2.5">
            <div
              className="w-7 h-7 rounded-lg text-white flex items-center justify-center font-black text-[11px] tracking-tight shadow-xs"
              style={{ background: 'linear-gradient(135deg, #141518 0%, #0B6BCB 100%)' }}
            >
              SC
            </div>
            <div className="flex items-baseline gap-2">
              <span className="font-bold text-[15px] tracking-tight text-[#141518]">SeqClone</span>
              <span className="hidden sm:inline px-1.5 py-0.5 rounded-md bg-emerald-50 text-[#0B7A56] border border-emerald-200/80 text-[10px] font-semibold tracking-wide">
                MIT · Zero GPL · 127.0.0.1
              </span>
            </div>
          </div>

          <nav
            className="flex items-center gap-1 p-1 rounded-xl border"
            style={{ background: 'var(--sc-bg-subtle)', borderColor: 'var(--sc-border-hairline)' }}
          >
            {(
              [
                ['msa', Layers, lang === 'zh' ? 'MSA & ESPript' : 'MSA & ESPript'],
                ['antibody', GitBranch, lang === 'zh' ? '抗体胚系 & 进化树' : 'Antibody & Tree'],
                ['cloning', Dna, lang === 'zh' ? '克隆 & 多片段组装' : 'Cloning & MoClo'],
                ['plate', Grid3X3, lang === 'zh' ? '孔板 & Twist/IDT 下单' : 'Plate & Order'],
              ] as Array<[Tab, any, string]>
            ).map(([k, Icon, label]) => (
              <button
                key={k}
                data-testid={`nav-${k}`}
                onClick={() => setTab(k)}
                className={`px-3 py-1.5 rounded-lg text-xs font-semibold flex items-center gap-1.5 transition cursor-pointer ${
                  tab === k
                    ? 'bg-white text-[#141518] shadow-xs border border-black/8'
                    : 'text-[#4B4F58] hover:text-[#141518] hover:bg-black/4 border border-transparent'
                }`}
              >
                <Icon className="w-3.5 h-3.5" style={{ color: tab === k ? 'var(--sc-accent)' : undefined }} />
                {label}
              </button>
            ))}
          </nav>
        </div>

        <div className="flex items-center gap-2.5">
          <span className="hidden lg:inline-flex items-center gap-1.5 text-[11px] font-medium text-[#4B4F58] px-2.5 py-1 rounded-full bg-white border border-black/8">
            <ShieldCheck className="w-3.5 h-3.5 text-[#0B7A56]" />
            {lang === 'zh' ? '纯本地隐私沙箱 · 配套 FigMOL / AssayLink' : 'Local-First · FigMOL / AssayLink'}
          </span>
          <button
            onClick={() => setLang((l) => (l === 'zh' ? 'en' : 'zh'))}
            className="px-2.5 py-1.5 rounded-lg text-xs font-semibold text-[#4B4F58] hover:text-[#141518] bg-white hover:bg-[#F1EFE9] border border-black/10 flex items-center gap-1 cursor-pointer transition"
          >
            <Globe className="w-3.5 h-3.5" /> {lang === 'zh' ? 'EN' : '中文'}
          </button>
        </div>
      </header>

      <main className="flex-1 max-w-7xl w-full mx-auto px-5 py-5">
        {initErr && (
          <div className="mb-3 px-3.5 py-2 rounded-xl bg-rose-50 border border-rose-200 text-xs text-rose-800 font-medium">
            {initErr}
          </div>
        )}
        {tab === 'msa' && (
          <MsaCanvasViewer
            lang={lang}
            msaData={msaData}
            msaText={msaText}
            wetlabOverlay={wetlabOverlay}
            demoWetlabCsv={catalog?.demo_wetlab_csv || ''}
            onMsaTextChange={setMsaText}
            onMsaLoaded={setMsaData}
            onWetlabLoaded={(rawTxt, mapped) => {
              setWetlabText(rawTxt);
              setWetlabOverlay(mapped);
            }}
          />
        )}
        {tab === 'antibody' && (
          <AntibodyPhyloPanel
            lang={lang}
            msaText={msaText}
            wetlabText={wetlabText}
            wetlabOverlay={wetlabOverlay}
            onSendToBatchCloning={(fastaText, vecId, hostName) => {
              setRelayFasta({ text: fastaText, vectorId: vecId, host: hostName, nonce: Date.now() });
              setTab('cloning');
            }}
          />
        )}
        {tab === 'cloning' && (
          <BatchCloningPanel
            lang={lang}
            batchRes={batchRes}
            relayFasta={relayFasta}
            multipartPreset={catalog?.multipart_preset || null}
            onBatchCompleted={setBatchRes}
          />
        )}
        {tab === 'plate' && <PlateOrderPanel lang={lang} batchRes={batchRes} />}
      </main>
    </div>
  );
}
