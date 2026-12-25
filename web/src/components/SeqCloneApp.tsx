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

  useEffect(() => {
    seqcloneApi
      .getSample('sample_msa_vhh.fasta')
      .then((txt) => {
        setMsaText(txt);
        return seqcloneApi.analyzeMsa({ text: txt });
      })
      .then(setMsaData)
      .catch(() => {});
  }, []);

  return (
    <div className="min-h-screen flex flex-col bg-slate-50 text-slate-900">
      <header className="h-13 bg-white border-b border-slate-200 px-4 flex items-center justify-between sticky top-0 z-30">
        <div className="flex items-center gap-3">
          <div className="flex items-center gap-2">
            <div className="w-7 h-7 rounded-lg bg-slate-900 text-white flex items-center justify-center font-black text-xs">
              SC
            </div>
            <span className="font-bold text-sm tracking-tight">SeqClone</span>
            <span className="hidden sm:inline px-1.5 py-0.5 rounded bg-emerald-50 text-emerald-700 border border-emerald-200 text-[10px] font-semibold">
              MIT · Zero GPL · 127.0.0.1
            </span>
          </div>

          <nav className="flex items-center gap-1 ml-2">
            {(
              [
                ['msa', Layers, lang === 'zh' ? 'MSA & ESPript' : 'MSA & ESPript'],
                ['antibody', GitBranch, lang === 'zh' ? '抗体编号 & 进化树' : 'Antibody & Tree'],
                ['cloning', Dna, lang === 'zh' ? '96/384 批量克隆' : 'Batch Cloning'],
                ['plate', Grid3X3, lang === 'zh' ? '孔板 & Twist/IDT 下单' : 'Plate & Order'],
              ] as Array<[Tab, any, string]>
            ).map(([k, Icon, label]) => (
              <button
                key={k}
                data-testid={`nav-${k}`}
                onClick={() => setTab(k)}
                className={`px-2.5 py-1.5 rounded-lg text-xs font-semibold flex items-center gap-1.5 transition cursor-pointer ${
                  tab === k ? 'bg-slate-900 text-white' : 'text-slate-600 hover:bg-slate-100'
                }`}
              >
                <Icon className="w-3.5 h-3.5" />
                {label}
              </button>
            ))}
          </nav>
        </div>

        <div className="flex items-center gap-2">
          <span className="hidden md:inline-flex items-center gap-1 text-[11px] text-slate-500">
            <ShieldCheck className="w-3.5 h-3.5 text-emerald-600" />
            {lang === 'zh' ? '纯本地隐私沙箱' : 'Local-First Sandbox'}
          </span>
          <button
            onClick={() => setLang((l) => (l === 'zh' ? 'en' : 'zh'))}
            className="px-2 py-1 rounded-lg text-xs font-semibold text-slate-600 hover:bg-slate-100 flex items-center gap-1 cursor-pointer"
          >
            <Globe className="w-3.5 h-3.5" /> {lang === 'zh' ? 'EN' : '中文'}
          </button>
        </div>
      </header>

      <main className="flex-1 max-w-6xl w-full mx-auto p-4">
        {tab === 'msa' && (
          <MsaCanvasViewer
            lang={lang}
            msaData={msaData}
            msaText={msaText}
            onMsaTextChange={setMsaText}
            onMsaLoaded={setMsaData}
          />
        )}
        {tab === 'antibody' && <AntibodyPhyloPanel lang={lang} msaText={msaText} />}
        {tab === 'cloning' && <BatchCloningPanel lang={lang} batchRes={batchRes} onBatchCompleted={setBatchRes} />}
        {tab === 'plate' && <PlateOrderPanel lang={lang} batchRes={batchRes} />}
      </main>
    </div>
  );
}
