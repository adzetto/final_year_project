const fs = require("fs");
const path = require("path");
const pptxgen = require("pptxgenjs");
const sharp = require("sharp");
const { chromium } = require("playwright");
const JSZip = require("jszip");
const S = new pptxgen().ShapeType;

const ROOT = path.resolve(__dirname, "..");
const SOURCE_HTML = "C:\\Users\\lenovo\\Documents\\HAYATIN_RITMI\\HayatinRitmi_Sunum_portable.html";
const OUT_DIR = path.join(ROOT, "output", "hayatin_ritmi");
const ASSET_DIR = path.join(OUT_DIR, "assets");
const PREVIEW_DIR = path.join(OUT_DIR, "previews");
const EDITABLE_PREVIEW_DIR = path.join(PREVIEW_DIR, "editable");
const EDITABLE_PPTX = path.join(OUT_DIR, "HayatinRitmi_Sunum_editable.pptx");
const EXACT_VISUAL_PPTX = path.join(OUT_DIR, "HayatinRitmi_Sunum_exact_visual.pptx");
const MONTAGE = path.join(PREVIEW_DIR, "montage.png");
const EDITABLE_MONTAGE = path.join(EDITABLE_PREVIEW_DIR, "montage.png");

const W = 13.333;
const H = 7.5;
const C = {
  bg: "F4F4F4",
  page: "DCDCDC",
  panel: "FAFAFA",
  ink: "0F1116",
  ink2: "1A1C24",
  muted: "5C6068",
  muted2: "82868F",
  line: "DCDD E1".replace(" ", ""),
  accent: "EF4234",
  accent2: "F59F87",
  accentSoft: "FDE6E3",
  gold: "F5A623",
  ok: "2EA36B",
  white: "FFFFFF",
  black: "000000",
};

const DATA = [
  {
    brand: true,
    brandWhite: true,
    cover: true,
    tag: "TÜBİTAK BİGG • 36 No'lu Çağrı • Sağlık ve İyi Yaşam",
    title: "Hayatın Ritmi.",
    lead:
      "12 derivasyonlu, e-tekstil giyilebilir EKG ve uçta yapay zekâ ile kalp krizini saniyeler içinde tespit edip otonom acil müdahaleyi başlatan tele-tıp ekosistemi.",
    summary: "E-TEKSTİL • 12 KANAL • UÇTA AI • OTONOM SOS",
    kicker: "Asansör Cümle • 22.05.2026 Jüri Ara Değerlendirme",
    page: "01 / 16",
  },
  {
    brand: true,
    corner: true,
    eyebrow: "Problem",
    title: "Kalp Hastalıkları:\nYılda 17,9 Milyon Ölüm.",
    subtitle:
      'Mevcut çözümler "klinik doğruluk" ile "hasta konforu" arasında bir tercih yapmak zorunda kalıyor. Üç temel zaafiyet, hayati riski büyütüyor.',
    numlist: [
      {
        n: "01",
        title: "Düşük Hasta Konforu",
        small: "Holter cihazları: kablo karmaşası, günlük yaşamı kilitleyen hantal yapı",
      },
      {
        n: "02",
        title: "Klinik Veri Eksikliği",
        small: "Akıllı saatler: yalnız 1–2 kanal — kalp krizi için klinik geçerlilik dışı",
      },
      {
        n: "03",
        title: "Otonom İletişim Zafiyeti",
        small: "Hasta bilinci kapalıysa kimseye haber gidemiyor — müdahale süresi uzuyor",
      },
    ],
    kicker: "17,9 milyon ölüm/yıl • DSÖ (2024) • TR: dolaşım sistemi #1 ölüm nedeni",
    page: "02 / 16",
  },
  {
    brand: true,
    eyebrow: "Mevcut Durum & Koşullar",
    title: "Sektörün İkilemi:\nKonfor mu, Doğruluk mu?",
    subtitle:
      "Pazardaki üç ana segment de zıt kutuplarda — kimsesi 12 derivasyon + e-tekstil + uçta AI'yi tek üründe sunmuyor.",
    cards: [
      {
        label: "Geleneksel Holter",
        body: "12 kanal — yüksek doğruluk ama günlük yaşamı kilitliyor; analiz günler sonra yapılıyor.",
        pills: ["Kablolu", "Geçmişe dönük", "Konforsuz"],
      },
      {
        label: "Akıllı Saatler",
        body: "Konforlu fakat tek/iki kanal — miyokard enfarktüsü için tıp literatüründe yetersiz.",
        pills: ["Tüketici elektroniği", "Sınırlı kanal", "Klinik dışı"],
      },
      {
        label: "EKG Yamaları (Patch)",
        body: "Daha ergonomik ama yine 12 kanal değil ve otonom SOS akışı yok — bilinci kapalı hasta yalnız.",
        pills: ["Tek elektrot", "Yapışkan/tek kullanım", "SOS yok"],
      },
    ],
    kicker: "Mavi Okyanus: Konfor × Klinik × Otonom kesişimi henüz dolmamış.",
    page: "03 / 16",
  },
  {
    corner: true,
    eyebrow: "İhtiyaç, Fırsatlar & Trendler",
    title: "Pazar Rüzgârı Arkamızda.",
    subtitle:
      'Beş makro trend "Hayatın Ritmi" iş fikrini tetikliyor: yaşlanan nüfus, koruyucu hekimlik, tele-tıp, e-tekstil ve uçta AI.',
    statCards: [
      {
        big: "%15–20",
        label: "Yıllık CAGR",
        body: "Giyilebilir tıbbi cihazlar pazarı — önümüzdeki 5 yıl çift haneli büyüme öngörülüyor.",
      },
      {
        big: "#1 Ölüm Nedeni",
        label: "Türkiye İhtiyacı",
        body: "TÜİK & Sağlık Bakanlığı verileri: iskemik kalp hastalıkları TR'de ölüm nedenleri arasında ilk sırada.",
      },
      {
        big: "Yaşlanan Nüfus",
        label: "Yapısal Talep",
        body: '65+ yaş oranı hızla artıyor; sağlık sistemlerinde "tedaviden koruyucu hekimliğe" geçiş zorunlu.',
      },
      {
        big: "MDR & GDPR",
        label: "Regülasyon Avantajı",
        body: "Sınıf IIa/IIb sertifikasyonu Avrupa + MENA pazarına doğrudan giriş kapısı açıyor.",
      },
    ],
    kicker: 'Sektör "tedaviden korumaya" geçiyor — biz tam ortasındayız.',
    page: "04 / 16",
  },
  {
    brand: true,
    eyebrow: "Çözümümüz / Ürünümüz",
    title: "E-Tekstil Konforu +\nAltın Standart Klinik Veri.",
    subtitle:
      "İç giyime entegre, 12 derivasyonlu, uçta çalışan AI ve uzman kardiyolog onaylı kapalı-döngü otonom acil bildirim — hepsi tek üründe.",
    statCards: [
      {
        label: "Hasta Konforu",
        body: 'İletken iplik + kuru karbon elektrot ile iç giyime entegre; günlük kıyafet rutinine "görünmez" yerleşir.',
      },
      {
        label: "Klinik Geçerlilik",
        body: '12 derivasyonlu ölçüm — Holter düzeyinde "altın standart" tıbbi doğruluk; miyokard enfarktüsü tespiti için yeterli.',
      },
      {
        label: "Otonom Acil Bildirim",
        body: "Hasta bilinci kapalı olsa bile uçtaki AI uzman kardiyolog onayı sonrası 112'ye konum + 12 kanal EKG yollar.",
      },
      {
        label: "Saniyeler İçinde Karar",
        body: "Uçta işleme: bulut beklemeden, gecikmesiz analiz — anlık aksiyon, anlık hayat kurtarma.",
      },
    ],
    kicker: 'Hayati Müdahale: Dr. Tüfenk — "Anlık müdahale hayat kurtarıcıdır."',
    page: "05 / 16",
  },
  {
    corner: true,
    eyebrow: "Görsel Materyaller",
    title: "Uçtan Uca Sistem Mimarisi.",
    subtitle: "Donanım → sinyal işleme → uçta AI → mobil → uzman onayı → otonom SOS. Tam kapalı döngü.",
    architecture: [
      ["01 · GİYSİ", "E-Tekstil Sensör", "İletken iplik, 12 elektrot, yıkanabilir"],
      ["02 · DONANIM", "ADS1293 + STM32", "24-bit AFE • 250 Hz • SPI/DMA"],
      ["03 · UÇTA AI", "DCA-CNN INT8", "22–38 ms çıkarım • TFLite QAT"],
      ["04 · BLE 5.0", "AES-128 Şifreli", "nRF52832 • 2 Mbps"],
      ["05 · MOBİL", "Android (Kotlin)", "Jetpack Compose • StateFlow"],
      ["06 · ONAY", "Uzman Kardiyolog", "Anlık doğrulama paneli (B2B/B2G)"],
      ["07 · OTONOM SOS", "112 + Yakınlar", "GPS + 12-kanal EKG raporu"],
      ["08 · BULUT", "KVKK/GDPR", "Uçtan uca şifreli, anonim"],
    ],
    flow: [
      ["EKG", "e-tekstil"],
      ["ADC", "24-bit"],
      ["AI", "uçta"],
      ["BLE", "şifreli"],
      ["DOĞRULA", "kardiyolog"],
      ["SOS", "otonom"],
    ],
    kicker: "Donanım + AI + Mobil + Hekim + Bulut — uçtan uca",
    page: "06 / 16",
  },
  {
    eyebrow: "Değer Önerisi",
    title: "Üç Eksenden Eşsiz Üstünlük.",
    subtitle:
      'Donanımsal, yazılımsal ve sistemsel farklılaşma — rakiplerin "tercih etmek zorunda kaldığı" özellikleri tek üründe birleştiriyoruz.',
    cards: [
      {
        big: "01",
        label: "Donanımsal Farklılaşma",
        body: "İletken iplik + e-tekstil ile 12 derivasyon ölçümünü günlük kıyafete görünmez entegre ediyoruz. Holter konforsuzluğu sona eriyor.",
      },
      {
        big: "02",
        label: "Yazılımsal Farklılaşma",
        body: "Pazardakilerin tersine veri uçta, anlık analiz ediliyor. Bulut beklemek yok; kriz saniyeler içinde tespit ediliyor.",
      },
      {
        big: "03",
        label: "Sistemsel Farklılaşma",
        body: "Hastanın bilinci kapalıyken bile: AI tespit → kardiyolog onayı → 112'ye otonom GPS + EKG. Kapalı-döngü, insan inisiyatifinden bağımsız.",
      },
    ],
    kicker: "Rakipler birini sunuyor — biz üçünü birden, kapalı bir döngüde.",
    page: "07 / 16",
  },
  {
    corner: true,
    eyebrow: "Hedef Pazar",
    title: "Huni Mantığı:\nTR → MENA → Global.",
    subtitle:
      "Üç segmentli müşteri tabanı (B2C / B2B / B2G); kısa vadede TR yüksek-risk hastalar, orta vadede MDR avantajıyla Avrupa, uzun vadede küresel tele-kardiyoloji.",
    funnel: [
      ["SOM • Kısa Vade", "Türkiye", "Yüksek-risk hastalar, kardiyoloji klinikleri, sigorta"],
      ["SAM • Orta Vade", "Avrupa + MENA", "MDR IIa/IIb sertifikasyonu sonrası"],
      ["TAM • Uzun Vade", "Küresel", "Milyar dolar hacimli giyilebilir kardiyak tele-metri"],
    ],
    bullets: [
      ["B2C", "Bireysel Kullanıcılar", "Taburcu olmuş MI hastaları, ailesel risk taşıyanlar, kronik aritmi, yalnız yaşayan 65+"],
      [
        "B2B",
        "Sağlık Kurumları & Sigortalar",
        "Özel hastane, kardiyoloji kliniği, bakımevi, tele-tıp sağlayıcı, özel sağlık sigortaları",
      ],
      ["B2G", "Kamu Kurumları", "Sağlık Bakanlığı: koruyucu hekimlik, evde sağlık hizmetleri politikaları"],
    ],
    kicker: "Pazar büyüklüğü: %15–20 CAGR, on milyarlarca USD küresel",
    page: "08 / 16",
  },
  {
    eyebrow: "İş Modeli & Satış Planı",
    title: "Hibrit Gelir Modeli:\nDonanım × Abonelik × Sarf.",
    subtitle:
      "Tek seferlik donanım satışı ilk nakdi getiriyor; yinelenen yazılım aboneliği ve sarf satışı sürdürülebilir ARR'yi büyütüyor. B2B/B2G ile ölçekleniyoruz.",
    cards: [
      {
        label: "B2C — Donanım Satışı",
        body: "E-tekstil + gömülü modül tek seferlik satış. 7/24 AI + SOS herkese ücretsiz/standart.",
        pills: ["Tek seferlik", "Can suyu"],
      },
      {
        label: "B2C — Premium Abonelik",
        body: "Trend analizleri, kardiyolog yorumlu raporlar, e-Nabız PDF, risk haritası. Aylık/yıllık.",
        pills: ["Freemium", "ARR motoru"],
      },
      {
        label: "B2B — Kurumsal Panel",
        body: "Hastane/klinik/bakımevi için kullanıcı başı aylık lisans. Sigorta için toplu paket/uzun kiralama.",
        pills: ["SaaS", "Yüksek LTV"],
      },
      {
        label: "B2G + Sarf",
        body: "Sağlık Bakanlığı: evde sağlık & koruyucu hekimlik hizmet alımı. E-tekstil yenileme = yedek parça geliri.",
        pills: ["Kamu", "Sürekli gelir"],
      },
    ],
    flow: [
      ["GTM 1", "İYTE pilot"],
      ["GTM 2", "3 özel hastane MoU"],
      ["GTM 3", "Sigorta paketi"],
      ["GTM 4", "MDR + AB ihracatı"],
    ],
    kicker: "Bütçe: ~1.500.000 TL BİGG • Cash burn → Ar-Ge ve klinik test odaklı",
    page: "09 / 16",
  },
  {
    corner: true,
    eyebrow: "Rakip Analizi",
    title: 'Rekabet Matrisinde\nTek "Tam Çözüm".',
    table: [
      ["Özellik", "Holter", "Akıllı Saatler", "EKG Yamaları", "Hayatın Ritmi"],
      ["Hasta Konforu", "Düşük (kablolu)", "Yüksek", "Orta (yapışkan)", "Çok Yüksek (e-tekstil)"],
      ["Klinik Kanal", "12 (Yüksek)", "1–2 (Düşük)", "1 (Düşük)", "12 (Altın Standart)"],
      ["Analiz Zamanı", "Geçmişe Dönük", "Anlık (sınırlı)", "Anlık (sınırlı)", "Anlık, Uçta AI"],
      ["Acil Bildirim", "Yok", "Kısıtlı (kullanıcı)", "Yok", "Otonom + Hekim Onaylı"],
      ["Sertifikasyon", "Sınıf IIa/IIb", "Tüketici elektroniği", "Sınıf IIa", "Hedef: Sınıf IIa/IIb (MDR)"],
      ["Sarf Atığı", "Yüksek", "Yok", "Çok yüksek (atılır)", "Sıfır (yıkanabilir)"],
    ],
    kicker: '"Konfor ↔ Doğruluk ↔ Otonomluk" üçgeninde tek tam çözüm',
    page: "10 / 16",
  },
  {
    eyebrow: "İnfografik & Veriler",
    title: "Sayılarla Problem ve Fırsat.",
    metrics: [
      ["17.9M", "Yıllık Kardiyovasküler Ölüm", "Kaynak: DSÖ, 2024"],
      ["#1", "Türkiye'de Ölüm Nedeni", "Kaynak: TÜİK / Sağlık Bakanlığı"],
      ["%15–20", "Giyilebilir Medikal CAGR", "5 yıllık öngörü"],
    ],
    chartTitle: "EE491 Bitirme — HeartBeat MVP Sonuçları",
    chartBars: [
      ["96.7%", "Stage-1\nAritmi", 0.88, false],
      ["96.6%", "Stage-1\nBal. Acc.", 0.87, false],
      ["79.0%", "Stage-2\nMI", 0.71, true],
      ["79.0%", "Stage-2\nBal. Acc.", 0.71, true],
    ],
    chartNote:
      "Tek-kanal ResNet1D MVP. Tam ürün 12 kanal + DCA-CNN ile çıkacak — ekibin doğruladığı kanıt zemini.",
    kicker: "Problem büyük • Pazar büyüyor • Teknoloji doğrulandı",
    page: "11 / 16",
  },
  {
    corner: true,
    eyebrow: "Teknoloji Doğrulama Süreci",
    title: "THS 3 — Kritik İşlev Kanıtlandı.",
    subtitle:
      'EE491 bitirme projesi "HeartBeat" ile uçtan uca MVP kanıtlandı: AD8232+ADS1220+STM32+BLE, ResNet1D iki-aşamalı tespit, %96.6 Stage-1.',
    kpis: [
      ["96.6%", "Stage-1 Aritmi", "Sinus vs Arrhythmia balanced acc."],
      ["79%", "Stage-2 MI", "Normal vs MI — daha geniş veri ile artacak"],
      ["<40ms", "Uçta Çıkarım", "TFLite INT8 QAT, mobilde benchmark"],
      ["2.1MB", "Bellek Ayak İzi", "Gömülü mobilde çalışacak boyut"],
    ],
    flow: [
      ["THS 3 ✓", "Tek-kanal MVP"],
      ["THS 4", "3-kanal e-tekstil prototip"],
      ["THS 5", "Saha pilotu (60+ saat)"],
      ["THS 6", "12-kanal entegre demo"],
      ["THS 7", "MDR hazırlık"],
    ],
    pills: [
      "DCA-CNN (1/3/12 kanal adaptif)",
      "PyTorch → ONNX → TFLite INT8",
      "Pan–Tompkins QRS",
      "Daubechies-4 denoise",
      "Squeeze-Excitation Attention",
      "Faz Regülarizasyonu",
      "İYTE Biyofizik Lab. (Doç. Dr. Güler)",
      "Klinik Onay: Dr. Tüfenk (Kardiyoloji)",
    ],
    kicker: "THS 3 → THS 7 yol haritası • 18 ayda klinik validasyona hazır",
    page: "12 / 16",
  },
  {
    brand: true,
    team: true,
    eyebrow: "Ekip Yapısı",
    title: "5 Mühendis + 2 Danışman.",
    subtitle:
      "İYTE Elektrik-Elektronik Mühendisliği çekirdeği — donanım, AI, sinyal işleme, mobil ve ürün; akademik ve klinik danışmanlık ile uçtan uca uzmanlık.",
    members: [
      ["Eyüp Yusuf Gülüm", "Kurucu • CEO & CTO", "Donanım & Sistem Mimarı"],
      ["İsmail Sakcı", "Proje Yöneticisi", "İş Geliştirme & Operasyon"],
      ["Süleyman F. Uslu", "HR • Sinyal İşleme", "Donanım & Gömülü Müh."],
      ["Onur Kulan", "Mobil & Yazılım", "Android / Bulut Mühendisi"],
      ["Muhammet Yağcıoğlu", "Lead Product Designer • AI Lideri", "UX & AI Engineer"],
      ["Dr. M. Z. Ünlü", "Akademik Danışman", "İYTE EEE Bölümü"],
      ["Dr. Mücahit Tüfenk", "Tıbbi Danışman", "Uzman Kardiyolog (No: 92627)"],
      ["Doç. Dr. G. Güler", "İYTE Biyofizik Lab.", "Niyet Mektubu (20.05.2026)"],
    ],
    kicker: "Akademik + Klinik + Mühendislik — imzalı kurumsal destek mektupları dosyada",
    page: "13 / 16",
  },
  {
    corner: true,
    eyebrow: "Gelecek Hedefleri & Yol Haritası",
    title: "MVP'den Küresel İhracata.",
    subtitle: "18 aylık BİGG fazından sonra 5 yıllık ölçeklenme planı.",
    stops: [
      ["0–6 Ay • MVP+", "12-kanal e-tekstil prototip, sahada %95+ doğruluk, 60+ saat pilot."],
      ["6–18 Ay • Sertifikasyon", "MDR Sınıf IIa/IIb, etik kurul, klinik test."],
      ["18–36 Ay • Ticarileşme", "TR'de premium hastane + sigorta paketi; tele-kardiyoloji ekosistemi."],
      ["3–5 Yıl • Global", "TR merkezli, MDR'li küresel tele-tıp ihracatçısı."],
    ],
    kicker: "Sürdürülebilirlik: yıkanabilir sensör → sıfır tıbbi atık + döngüsel ekonomi",
    page: "14 / 16",
  },
  {
    eyebrow: "Neden Hayatın Ritmi?",
    title: "Doğru Ekip,\nDoğru An, Doğru Teknoloji.",
    cards: [
      {
        label: "Kanıtlanmış Ekip",
        body: "EE491 bitirme projesi ile uçtan uca MVP'yi birlikte tasarlayıp üreten 5 kişilik ekip; %96.6 sonucuyla yeteneğini sahada kanıtladı.",
      },
      {
        label: "Kurumsal Destek",
        body: "İYTE Biyofizik Lab. (Doç. Dr. Güler) altyapı niyet mektubu + Uzman Kardiyolog Dr. Tüfenk tıbbi destek — imzalı belgeler.",
      },
      {
        label: "Net Pazar Çekişi",
        body: "TR'de ölüm nedeni #1, küresel pazar %15–20 CAGR, MDR ile AB'ye doğrudan giriş, kamu için B2G geçişi mümkün.",
      },
    ],
    kicker: "Hayatın Ritmi: kalp atışlarını izlemekle kalmıyor, hayat kurtarıyor.",
    page: "15 / 16",
  },
  {
    brand: true,
    corner: true,
    closing: true,
    tag: "Teşekkürler — BİGG Jüri Ara Değerlendirme • 22.05.2026",
    title: "Hayatın Ritmi'ne\nortak olun.",
    lead: "Türkiye'nin yerli, giyilebilir kardiyovasküler güvenlik standardını birlikte inşa edelim.",
    contact: [
      ["Kurucu", "Eyüp Yusuf Gülüm"],
      ["E-posta", "eyupyusufylm@gmail.com"],
      ["Telefon", "+90 553 117 86 71"],
      ["Kurum", "İYTE • Elektronik & Haberleşme"],
      ["Danışman", "Dr. Mehmet Zübeyir Ünlü"],
    ],
    page: "16 / 16",
  },
];

function ensureDirs() {
  for (const dir of [OUT_DIR, ASSET_DIR, PREVIEW_DIR, EDITABLE_PREVIEW_DIR]) fs.mkdirSync(dir, { recursive: true });
}

function norm(s) {
  return String(s ?? "").replace(/\s+/g, " ").trim();
}

function noHash(color) {
  return color.replace(/^#/, "");
}

function baseTextOptions(opts = {}) {
  return {
    fontFace: opts.fontFace || "Inter",
    fontSize: opts.fontSize || 12,
    color: noHash(opts.color || C.ink),
    bold: Boolean(opts.bold),
    italic: Boolean(opts.italic),
    align: opts.align || "left",
    valign: opts.valign || "top",
    margin: opts.margin ?? 0.03,
    breakLine: false,
    fit: "shrink",
    ...opts.extra,
  };
}

function text(slide, value, x, y, w, h, opts = {}) {
  if (value == null || value === "") return;
  slide.addText(String(value), { x, y, w, h, ...baseTextOptions(opts) });
}

function rect(slide, x, y, w, h, opts = {}) {
  slide.addShape(opts.shape || S.roundRect, {
    x,
    y,
    w,
    h,
    rectRadius: opts.radius || 0.08,
    fill: { color: noHash(opts.fill || C.white), transparency: opts.fillTransparency || 0 },
    line: opts.line === false ? { color: noHash(opts.fill || C.white), transparency: 100 } : {
      color: noHash(opts.lineColor || C.line),
      transparency: opts.lineTransparency || 0,
      width: opts.lineWidth || 0.6,
    },
    rotate: opts.rotate || 0,
  });
}

function line(slide, x, y, w, h, opts = {}) {
  slide.addShape(S.line, {
    x,
    y,
    w,
    h,
    line: {
      color: noHash(opts.color || C.line),
      width: opts.width || 1,
      dash: opts.dash,
      beginArrowType: opts.beginArrowType,
      endArrowType: opts.endArrowType,
      transparency: opts.transparency || 0,
    },
  });
}

function addCorner(slide) {
  slide.addShape(S.rtTriangle, {
    x: 0,
    y: 0,
    w: 0.72,
    h: 0.72,
    fill: { color: C.accent },
    line: { color: C.accent, transparency: 100 },
    rotate: 0,
  });
}

function addBrand(slide, white = false) {
  slide.addShape(S.rect, {
    x: 11.08,
    y: 0.22,
    w: 0.12,
    h: 0.12,
    rotate: 45,
    fill: { color: C.accent },
    line: { color: C.accent, transparency: 100 },
  });
  text(slide, "Hayatın Ritmi", 11.26, 0.16, 1.35, 0.22, {
    fontSize: 8.2,
    bold: true,
    color: white ? C.white : C.muted,
  });
}

function addHeader(slide, slideData) {
  if (slideData.corner) addCorner(slide);
  if (slideData.brand) addBrand(slide, slideData.brandWhite);
  if (slideData.eyebrow) {
    slide.addShape(S.triangle, {
      x: 0.58,
      y: 0.56,
      w: 0.09,
      h: 0.09,
      fill: { color: C.accent },
      line: { color: C.accent, transparency: 100 },
      rotate: 90,
    });
    text(slide, slideData.eyebrow, 0.72, 0.51, 5.0, 0.22, {
      fontSize: 8.8,
      bold: true,
      color: C.accent,
      charSpace: 0.8,
    });
  }
  if (slideData.title) {
    text(slide, slideData.title, 0.58, slideData.eyebrow ? 0.84 : 0.7, 8.6, 0.94, {
      fontSize: slideData.title.includes("\n") ? 30 : 32,
      bold: true,
      color: C.ink,
      extra: { breakLine: true, fit: "shrink" },
    });
  }
  if (slideData.subtitle) {
    const y = slideData.title && slideData.title.includes("\n") ? 1.84 : 1.52;
    text(slide, slideData.subtitle, 0.58, y, 9.4, 0.5, {
      fontSize: 10.8,
      color: C.muted,
      extra: { breakLine: false, fit: "shrink" },
    });
  }
}

function addFooter(slide, slideData, white = false) {
  if (slideData.kicker) {
    text(slide, slideData.kicker, 0.58, 7.12, 8.7, 0.18, {
      fontSize: 7.2,
      bold: true,
      color: white ? "CFD0D4" : C.muted,
    });
  }
  if (slideData.page) {
    text(slide, slideData.page, 11.98, 7.12, 0.78, 0.18, {
      fontSize: 7.2,
      fontFace: "JetBrains Mono",
      color: white ? "CFD0D4" : C.muted2,
      align: "right",
    });
  }
}

function addPill(slide, label, x, y, w, solid = false) {
  rect(slide, x, y, w, 0.22, {
    fill: solid ? C.accent : "F4F4F4",
    lineColor: solid ? C.accent : C.line,
    radius: 0.07,
  });
  text(slide, label, x + 0.06, y + 0.045, w - 0.12, 0.12, {
    fontSize: 6.2,
    bold: true,
    color: solid ? C.white : C.muted,
    align: "center",
  });
}

function addCard(slide, card, x, y, w, h, opts = {}) {
  rect(slide, x, y, w, h, {
    fill: opts.fill || (opts.accent ? C.accentSoft : C.white),
    lineColor: opts.lineColor || C.line,
    radius: 0.08,
  });
  let cy = y + 0.18;
  if (card.big) {
    text(slide, card.big, x + 0.18, cy, w - 0.36, 0.34, {
      fontSize: opts.bigFont || 17,
      bold: true,
      color: opts.bigColor || C.ink,
    });
    cy += 0.42;
  }
  if (card.label) {
    text(slide, card.label, x + 0.18, cy, w - 0.36, 0.26, {
      fontSize: opts.labelFont || 9.2,
      bold: true,
      color: C.accent,
    });
    cy += 0.33;
  }
  if (card.body) {
    text(slide, card.body, x + 0.18, cy, w - 0.36, h - (cy - y) - 0.45, {
      fontSize: opts.bodyFont || 8.5,
      color: C.ink2,
      extra: { breakLine: false, fit: "shrink" },
    });
  }
  if (card.pills?.length) {
    let px = x + 0.18;
    const py = y + h - 0.35;
    for (let i = 0; i < card.pills.length; i++) {
      const p = card.pills[i];
      const pw = Math.min(0.24 + p.length * 0.048, w - 0.36);
      if (px + pw > x + w - 0.18) break;
      addPill(slide, p, px, py, pw, i === 1 && opts.solidSecondPill);
      px += pw + 0.06;
    }
  }
}

function addFlow(slide, flow, x, y, w, opts = {}) {
  const gap = opts.gap ?? 0.08;
  const arrowW = opts.arrowW ?? 0.16;
  const stepW = (w - (flow.length - 1) * (gap * 2 + arrowW)) / flow.length;
  flow.forEach((step, i) => {
    const sx = x + i * (stepW + arrowW + gap * 2);
    rect(slide, sx, y, stepW, opts.h || 0.45, { fill: opts.fill || C.white, lineColor: C.line, radius: 0.08 });
    text(slide, step[0], sx + 0.05, y + 0.08, stepW - 0.1, 0.12, {
      fontSize: opts.topFont || 7.5,
      bold: true,
      color: C.accent,
      align: "center",
    });
    text(slide, step[1], sx + 0.05, y + 0.23, stepW - 0.1, 0.12, {
      fontSize: opts.botFont || 6.9,
      color: C.ink2,
      align: "center",
    });
    if (i < flow.length - 1) {
      text(slide, "→", sx + stepW + gap, y + 0.16, arrowW, 0.15, {
        fontSize: 12,
        bold: true,
        color: C.accent,
        align: "center",
      });
    }
  });
}

async function extractImages() {
  const html = fs.readFileSync(SOURCE_HTML, "utf8");
  const matches = [...html.matchAll(/data:image\/([^;]+);base64,([^'")]+)/g)];
  const avatarPaths = [];
  let coverPath = null;

  for (let i = 0; i < matches.length; i++) {
    const type = matches[i][1].toLowerCase();
    const data = matches[i][2];
    const buf = Buffer.from(data, "base64");
    if (type === "avif") {
      const raw = path.join(ASSET_DIR, "cover_raw.avif");
      coverPath = path.join(ASSET_DIR, "cover_bg.png");
      fs.writeFileSync(raw, buf);
      await sharp(buf).resize(1920, 1080, { fit: "cover" }).png().toFile(coverPath);
    } else if (type === "jpeg" || type === "jpg") {
      const out = path.join(ASSET_DIR, `avatar_${avatarPaths.length + 1}.png`);
      const mask = Buffer.from(
        `<svg width="220" height="220"><circle cx="110" cy="110" r="110" fill="white"/></svg>`,
      );
      await sharp(buf)
        .resize(220, 220, { fit: "cover" })
        .composite([{ input: mask, blend: "dest-in" }])
        .png()
        .toFile(out);
      avatarPaths.push(out);
    }
  }
  return { coverPath, avatarPaths };
}

function createPptx() {
  const pptx = new pptxgen();
  pptx.layout = "LAYOUT_WIDE";
  pptx.author = "Codex";
  pptx.company = "OpenAI";
  pptx.subject = "Hayatın Ritmi";
  pptx.title = "Hayatın Ritmi — BİGG Jüri Ara Değerlendirme • 22 Mayıs 2026";
  pptx.lang = "tr-TR";
  pptx.theme = {
    headFontFace: "Inter",
    bodyFontFace: "Inter",
    lang: "tr-TR",
  };
  pptx.defineLayout({ name: "CUSTOM_WIDE", width: W, height: H });
  pptx.layout = "CUSTOM_WIDE";
  return pptx;
}

function drawCover(slide, d, assets) {
  slide.background = { color: C.black };
  if (assets.coverPath) slide.addImage({ path: assets.coverPath, x: 0, y: 0, w: W, h: H });
  slide.addShape(S.rect, {
    x: 0,
    y: 0,
    w: W,
    h: H,
    fill: { color: C.black, transparency: 28 },
    line: { color: C.black, transparency: 100 },
  });
  addCorner(slide);
  addBrand(slide, true);
  text(slide, d.tag, 0.8, 1.45, 5.7, 0.25, { fontSize: 8.5, bold: true, color: "FF8478" });
  text(slide, d.title, 0.8, 1.78, 6.5, 0.62, { fontSize: 43, bold: true, color: C.white });
  text(slide, d.lead, 0.8, 2.55, 7.0, 0.7, { fontSize: 14.2, color: "DCDD E2".replace(" ", "") });
  rect(slide, 0.8, 3.45, 3.55, 0.34, { fill: C.accent, lineColor: C.accent, radius: 0.08 });
  text(slide, d.summary, 0.92, 3.55, 3.31, 0.11, { fontSize: 7.6, bold: true, color: C.white, align: "center" });
  line(slide, 0.0, 5.56, W, 0, { color: C.accent, width: 1.4, transparency: 20 });
  addFooter(slide, d, true);
}

function drawClosing(slide, d) {
  slide.background = { color: C.bg };
  addCorner(slide);
  addBrand(slide, false);
  line(slide, 8.25, 0.88, 4.55, 0, { color: C.accent, width: 1.2, transparency: 25 });
  text(slide, d.tag, 0.8, 1.35, 6.7, 0.25, { fontSize: 9.2, bold: true, color: C.accent });
  text(slide, d.title, 0.8, 1.78, 8.0, 1.16, { fontSize: 43, bold: true, color: C.ink });
  text(slide, d.lead, 0.8, 3.18, 7.3, 0.4, { fontSize: 15, color: C.muted });
  const startX = 0.8;
  const startY = 4.15;
  const cw = 2.38;
  d.contact.forEach((c, i) => {
    const x = startX + (i % 3) * (cw + 0.18);
    const y = startY + Math.floor(i / 3) * 0.88;
    rect(slide, x, y, cw, 0.62, { fill: C.white, lineColor: C.line, radius: 0.07 });
    text(slide, c[0], x + 0.13, y + 0.1, cw - 0.26, 0.12, { fontSize: 7.3, bold: true, color: C.accent });
    text(slide, c[1], x + 0.13, y + 0.31, cw - 0.26, 0.16, { fontSize: 8.5, bold: true, color: C.ink });
  });
  addFooter(slide, d);
}

function drawGeneric(slide, d, assets) {
  slide.background = { color: C.bg };
  addHeader(slide, d);

  if (d.numlist) {
    d.numlist.forEach((it, i) => {
      const y = 2.55 + i * 1.12;
      text(slide, it.n, 0.78, y + 0.05, 0.6, 0.26, { fontSize: 17, bold: true, color: C.accent, fontFace: "JetBrains Mono" });
      text(slide, it.title, 1.55, y, 5.5, 0.28, { fontSize: 17, bold: true, color: C.ink });
      text(slide, it.small, 1.55, y + 0.36, 8.2, 0.22, { fontSize: 10.5, color: C.muted });
      if (i < d.numlist.length - 1) line(slide, 1.55, y + 0.8, 8.6, 0, { color: C.line, width: 0.7 });
    });
  }

  if (d.cards && !d.team) {
    const count = d.cards.length;
    if (count === 3) {
      d.cards.forEach((card, i) => addCard(slide, card, 0.62 + i * 4.13, 2.55, 3.74, 3.2, { bodyFont: 8.5 }));
    } else if (count === 4) {
      d.cards.forEach((card, i) =>
        addCard(slide, card, 0.58 + i * 3.12, 2.35, 2.83, 3.35, { bodyFont: 7.4, solidSecondPill: true }),
      );
      if (d.flow) addFlow(slide, d.flow, 0.72, 6.12, 11.6, { h: 0.42, topFont: 7, botFont: 6.4 });
    }
  }

  if (d.statCards) {
    const twoByTwo = d.statCards.length === 4 && !d.cards;
    d.statCards.forEach((card, i) => {
      const x = twoByTwo ? 0.72 + (i % 2) * 5.35 : 0.72 + (i % 2) * 5.35;
      const y = twoByTwo ? 2.45 + Math.floor(i / 2) * 1.55 : 2.5 + Math.floor(i / 2) * 1.55;
      addCard(slide, card, x, y, 5.02, 1.25, { accent: true, bigFont: 18, bodyFont: 8.4 });
    });
  }

  if (d.architecture) {
    const bx = 0.7;
    const by = 2.5;
    const bw = 2.84;
    const bh = 0.86;
    d.architecture.forEach((box, i) => {
      const x = bx + (i % 4) * (bw + 0.22);
      const y = by + Math.floor(i / 4) * (bh + 0.22);
      rect(slide, x, y, bw, bh, { fill: C.white, lineColor: C.line, radius: 0.07 });
      text(slide, box[0], x + 0.13, y + 0.1, bw - 0.26, 0.14, { fontSize: 7.1, bold: true, color: C.accent });
      text(slide, box[1], x + 0.13, y + 0.32, bw - 0.26, 0.16, { fontSize: 10.0, bold: true, color: C.ink });
      text(slide, box[2], x + 0.13, y + 0.58, bw - 0.26, 0.12, { fontSize: 6.8, color: C.muted });
    });
    addFlow(slide, d.flow, 0.8, 5.45, 11.8, { h: 0.46, topFont: 7.4, botFont: 6.8 });
  }

  if (d.funnel) {
    d.funnel.forEach((f, i) => {
      const x = 0.72 + i * 0.28;
      const y = 2.52 + i * 0.96;
      const w = 5.25 - i * 0.56;
      rect(slide, x, y, w, 0.72, { fill: i === 0 ? C.accent : i === 1 ? C.accent2 : C.gold, line: false, radius: 0.08 });
      text(slide, f[0], x + 0.18, y + 0.11, 1.7, 0.12, { fontSize: 6.7, bold: true, color: C.white });
      text(slide, f[1], x + 0.18, y + 0.32, 1.9, 0.18, { fontSize: 11.5, bold: true, color: C.white });
      text(slide, f[2], x + 2.05, y + 0.2, w - 2.25, 0.24, { fontSize: 7.5, color: C.white });
    });
    d.bullets.forEach((b, i) => {
      const y = 2.45 + i * 1.06;
      text(slide, b[0], 7.0, y + 0.03, 0.35, 0.18, { fontSize: 9.2, bold: true, color: C.accent, fontFace: "JetBrains Mono" });
      text(slide, b[1], 7.45, y, 4.2, 0.19, { fontSize: 10.5, bold: true, color: C.ink });
      text(slide, b[2], 7.45, y + 0.28, 4.4, 0.26, { fontSize: 7.7, color: C.muted });
    });
  }

  if (d.table) drawTable(slide, d.table);
  if (d.metrics) drawMetrics(slide, d);
  if (d.kpis) drawTech(slide, d);
  if (d.team) drawTeam(slide, d, assets);
  if (d.stops) drawRoadmap(slide, d);
  addFooter(slide, d);
}

function drawTable(slide, rows) {
  const x = 0.58;
  const y = 2.05;
  const colW = [2.05, 2.14, 2.14, 2.14, 2.62];
  const rowH = 0.5;
  rows.forEach((row, r) => {
    let cx = x;
    row.forEach((cell, c) => {
      const isHeader = r === 0;
      const isBrand = c === 4;
      rect(slide, cx, y + r * rowH, colW[c], rowH, {
        fill: isHeader ? C.ink : isBrand ? C.accentSoft : C.white,
        lineColor: C.line,
        radius: 0.0,
        shape: S.rect,
      });
      text(slide, cell, cx + 0.08, y + r * rowH + 0.12, colW[c] - 0.16, 0.22, {
        fontSize: isHeader ? 7.7 : 7.3,
        bold: isHeader || isBrand || c === 0,
        color: isHeader ? C.white : isBrand ? C.ink : C.ink2,
        align: c === 0 ? "left" : "center",
      });
      cx += colW[c];
    });
  });
}

function drawMetrics(slide, d) {
  d.metrics.forEach((m, i) => {
    const x = 0.66 + i * 2.98;
    rect(slide, x, 2.25, 2.65, 1.32, { fill: C.white, lineColor: C.line, radius: 0.08 });
    text(slide, m[0], x + 0.18, 2.44, 2.29, 0.3, { fontSize: 22, bold: true, color: i === 2 ? C.accent : C.ink });
    text(slide, m[1], x + 0.18, 2.86, 2.29, 0.18, { fontSize: 8.3, bold: true, color: C.ink });
    text(slide, m[2], x + 0.18, 3.13, 2.29, 0.14, { fontSize: 6.8, color: C.muted });
  });
  rect(slide, 0.66, 3.92, 11.7, 2.0, { fill: C.white, lineColor: C.line, radius: 0.08 });
  text(slide, d.chartTitle, 0.92, 4.16, 4.4, 0.22, { fontSize: 10.2, bold: true, color: C.ink });
  const baseY = 5.28;
  const maxH = 0.95;
  d.chartBars.forEach((b, i) => {
    const bw = 0.7;
    const x = 5.7 + i * 0.95;
    const h = maxH * b[2];
    rect(slide, x, baseY - h, bw, h, { fill: b[3] ? C.gold : C.accent, line: false, radius: 0.03 });
    text(slide, b[0], x - 0.06, baseY - h - 0.22, bw + 0.12, 0.12, {
      fontSize: 7.4,
      bold: true,
      color: C.ink,
      align: "center",
      fontFace: "JetBrains Mono",
    });
    text(slide, b[1], x - 0.16, baseY + 0.1, bw + 0.32, 0.28, { fontSize: 6.4, color: C.muted, align: "center" });
  });
  text(slide, d.chartNote, 8.95, 4.55, 2.75, 0.78, { fontSize: 8.1, color: C.muted });
}

function drawTech(slide, d) {
  d.kpis.forEach((k, i) => {
    const x = 0.64 + i * 3.08;
    rect(slide, x, 2.45, 2.8, 1.08, { fill: C.white, lineColor: C.line, radius: 0.08 });
    text(slide, k[0], x + 0.15, 2.62, 2.5, 0.26, { fontSize: 20, bold: true, color: i < 2 ? C.accent : C.ink });
    text(slide, k[1], x + 0.15, 2.94, 2.5, 0.15, { fontSize: 8.0, bold: true, color: C.ink });
    text(slide, k[2], x + 0.15, 3.18, 2.5, 0.12, { fontSize: 6.7, color: C.muted });
  });
  addFlow(slide, d.flow, 0.62, 4.08, 12.0, { h: 0.5, topFont: 7.1, botFont: 6.4 });
  let x = 0.7;
  let y = 5.07;
  d.pills.forEach((p, i) => {
    const w = Math.min(0.42 + p.length * 0.062, 3.0);
    if (x + w > 12.4) {
      x = 0.7;
      y += 0.32;
    }
    addPill(slide, p, x, y, w, i === 0);
    x += w + 0.08;
  });
}

function drawTeam(slide, d, assets) {
  const startX = 0.64;
  const startY = 2.28;
  const gapX = 0.24;
  const gapY = 0.24;
  const mw = 2.9;
  const mh = 1.1;
  d.members.forEach((m, i) => {
    const x = startX + (i % 4) * (mw + gapX);
    const y = startY + Math.floor(i / 4) * (mh + gapY);
    rect(slide, x, y, mw, mh, { fill: C.white, lineColor: C.line, radius: 0.08 });
    if (i < 5 && assets.avatarPaths[i]) {
      slide.addImage({ path: assets.avatarPaths[i], x: x + 0.16, y: y + 0.18, w: 0.66, h: 0.66 });
    } else {
      slide.addShape(S.ellipse, {
        x: x + 0.16,
        y: y + 0.18,
        w: 0.66,
        h: 0.66,
        fill: { color: "D8D8D8" },
        line: { color: C.line, transparency: 100 },
      });
    }
    text(slide, m[0], x + 0.96, y + 0.17, mw - 1.1, 0.17, { fontSize: 8.8, bold: true, color: C.ink });
    text(slide, m[1], x + 0.96, y + 0.43, mw - 1.1, 0.15, { fontSize: 7.1, bold: true, color: C.ink2 });
    text(slide, m[2], x + 0.96, y + 0.62, mw - 1.1, 0.15, { fontSize: 7.0, color: C.muted });
  });
}

function drawRoadmap(slide, d) {
  line(slide, 0.9, 4.08, 11.55, 0, { color: "D6D6D8", width: 18 });
  line(slide, 0.9, 4.08, 11.55, 0, { color: "9A9A9E", width: 1, dash: "dash" });
  const points = [2.0, 5.2, 8.4, 11.55];
  d.stops.forEach((s, i) => {
    const px = points[i];
    slide.addShape(S.ellipse, {
      x: px - 0.08,
      y: 4.0,
      w: 0.16,
      h: 0.16,
      fill: { color: i < 2 ? C.accent : C.gold },
      line: { color: i < 2 ? C.accent : C.gold, transparency: 100 },
    });
    const above = i % 2 === 0;
    line(slide, px, above ? 3.95 : 4.25, 0, above ? -0.9 : 0.65, { color: "9A9A9E", width: 0.6, dash: "dash" });
    const boxY = above ? 2.74 : 4.95;
    rect(slide, px - 0.95, boxY, 1.9, 0.74, { fill: C.white, lineColor: C.line, radius: 0.07 });
    text(slide, s[0], px - 0.82, boxY + 0.12, 1.64, 0.15, { fontSize: 7.4, bold: true, color: C.ink });
    text(slide, s[1], px - 0.82, boxY + 0.36, 1.64, 0.25, { fontSize: 6.7, color: C.muted });
  });
}

async function buildEditablePptx(assets) {
  const pptx = createPptx();
  DATA.forEach((d) => {
    const slide = pptx.addSlide();
    if (d.cover) drawCover(slide, d, assets);
    else if (d.closing) drawClosing(slide, d);
    else drawGeneric(slide, d, assets);
  });
  await pptx.writeFile({ fileName: EDITABLE_PPTX });
}

async function screenshotHtmlSlides() {
  const chromeCandidates = [
    "C:\\Program Files\\Google\\Chrome\\Application\\chrome.exe",
    "C:\\Program Files (x86)\\Microsoft\\EdgeCore\\148.0.3967.70\\msedge.exe",
    "C:\\Program Files (x86)\\Microsoft\\EdgeWebView\\Application\\148.0.3967.70\\msedge.exe",
  ];
  const executablePath = chromeCandidates.find((p) => fs.existsSync(p));
  if (!executablePath) throw new Error("No local Chromium/Chrome/Edge executable found for screenshots.");
  const browser = await chromium.launch({ headless: true, executablePath });
  const page = await browser.newPage({ viewport: { width: 1600, height: 900 }, deviceScaleFactor: 1 });
  await page.goto("file:///" + SOURCE_HTML.replace(/\\/g, "/"));
  await page.addStyleTag({
    content:
      ".nav,.nav-trigger{display:none!important}" +
      ".slide{box-shadow:none!important;animation:none!important;opacity:1!important;transform:none!important;filter:none!important}" +
      ".slide.active{display:flex!important}" +
      ".card,.item,.ig-card,.kpi-card,.box,.seg,.bullet,.member,.stop,.bar{animation:none!important;opacity:1!important;transform:none!important;filter:none!important;transition:none!important}",
  });
  await page.waitForLoadState("domcontentloaded");
  const count = await page.locator("section.slide").count();
  const files = [];
  for (let i = 0; i < count; i++) {
    await page.evaluate((idx) => {
      const slides = [...document.querySelectorAll("section.slide")];
      slides.forEach((s, j) => {
        s.classList.remove("active", "prev");
        if (j === idx) s.classList.add("active");
      });
      const dots = [...document.querySelectorAll(".dot-i")];
      dots.forEach((d, j) => d.classList.toggle("on", j === idx));
    }, i);
    await page.waitForTimeout(60);
    const file = path.join(PREVIEW_DIR, `slide_${String(i + 1).padStart(2, "0")}.png`);
    await page.screenshot({ path: file, fullPage: false });
    files.push(file);
  }
  const sourceFragments = await page.evaluate(() => {
    const out = [];
    const walker = document.createTreeWalker(document.querySelector("#stage"), NodeFilter.SHOW_TEXT);
    while (walker.nextNode()) {
      const t = walker.currentNode.textContent.replace(/\s+/g, " ").trim();
      if (t) out.push(t);
    }
    document.querySelectorAll("section.slide .bar[data-v]").forEach((el) => out.push(el.getAttribute("data-v")));
    return [...new Set(out.filter(Boolean))];
  });
  await browser.close();
  return { files, sourceFragments };
}

async function buildExactVisualPptx(previewFiles) {
  const pptx = createPptx();
  pptx.title = "Hayatın Ritmi — exact visual export from HTML";
  for (const file of previewFiles) {
    const slide = pptx.addSlide();
    slide.background = { color: C.page };
    slide.addImage({ path: file, x: 0, y: 0, w: W, h: H });
  }
  await pptx.writeFile({ fileName: EXACT_VISUAL_PPTX });
}

async function renderEditablePptx() {
  const fsModule = await import("node:fs");
  const { PresentationFile, drawSlideToCtx } = await import(
    "file:///C:/Users/lenovo/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules/@oai/artifact-tool/dist/artifact_tool.mjs"
  );
  const { Canvas } = await import(
    "file:///C:/Users/lenovo/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules/@oai/artifact-tool/node_modules/skia-canvas/lib/index.mjs"
  );
  const presentation = await PresentationFile.importPptx(fsModule.readFileSync(EDITABLE_PPTX));
  const files = [];
  for (let i = 0; i < presentation.slides.items.length; i++) {
    const slide = presentation.slides.items[i];
    const canvas = new Canvas(Math.round(slide.frame.width), Math.round(slide.frame.height));
    const ctx = canvas.getContext("2d");
    await drawSlideToCtx(slide, presentation, ctx);
    const out = path.join(EDITABLE_PREVIEW_DIR, `editable_slide_${String(i + 1).padStart(2, "0")}.png`);
    fs.writeFileSync(out, await canvas.toBuffer("png"));
    files.push(out);
  }
  return files;
}

function decodeXml(s) {
  return s
    .replace(/&lt;/g, "<")
    .replace(/&gt;/g, ">")
    .replace(/&amp;/g, "&")
    .replace(/&quot;/g, '"')
    .replace(/&apos;/g, "'");
}

async function extractPptxText(pptxPath) {
  const zip = await JSZip.loadAsync(fs.readFileSync(pptxPath));
  const slideNames = Object.keys(zip.files)
    .filter((n) => /^ppt\/slides\/slide\d+\.xml$/.test(n))
    .sort((a, b) => Number(a.match(/slide(\d+)/)[1]) - Number(b.match(/slide(\d+)/)[1]));
  const texts = [];
  for (const name of slideNames) {
    const xml = await zip.file(name).async("string");
    for (const m of xml.matchAll(/<a:t>([\s\S]*?)<\/a:t>/g)) texts.push(decodeXml(m[1]));
  }
  return { slideCount: slideNames.length, text: norm(texts.join(" ")) };
}

async function validateEditable(sourceFragments) {
  const { slideCount, text } = await extractPptxText(EDITABLE_PPTX);
  const missing = [];
  for (const fragment of sourceFragments) {
    const f = norm(fragment);
    if (f && !text.includes(f)) missing.push(f);
  }
  const zip = await JSZip.loadAsync(fs.readFileSync(EDITABLE_PPTX));
  const allXml = (
    await Promise.all(
      Object.keys(zip.files)
        .filter((n) => /^ppt\/slides\/slide\d+\.xml$/.test(n))
        .map((n) => zip.file(n).async("string")),
    )
  ).join("\n");
  const placeholderHits = ["Slide Number", "Click to add", "Subtitle", "Title"].filter((needle) => allXml.includes(needle));
  return { slideCount, missing, placeholderHits };
}

async function inspectPngs(files) {
  const details = [];
  for (const file of files) {
    const meta = await sharp(file).metadata();
    const stats = await sharp(file).stats();
    const stdev = Math.max(...stats.channels.map((c) => c.stdev || 0));
    details.push({ file, width: meta.width, height: meta.height, stdev, ok: meta.width === 1600 && meta.height === 900 && stdev > 4 });
  }
  const composites = [];
  for (let i = 0; i < files.length; i++) {
    const input = await sharp(files[i]).resize(400, 225).png().toBuffer();
    composites.push({ input, left: (i % 4) * 400, top: Math.floor(i / 4) * 225 });
  }
  await sharp({ create: { width: 1600, height: 900, channels: 3, background: `#${C.page}` } })
    .composite(composites)
    .png()
    .toFile(MONTAGE);
  return details;
}

async function inspectEditablePngs(files) {
  const details = [];
  for (const file of files) {
    const meta = await sharp(file).metadata();
    const stats = await sharp(file).stats();
    const stdev = Math.max(...stats.channels.map((c) => c.stdev || 0));
    details.push({ file, width: meta.width, height: meta.height, stdev, ok: meta.width >= 1270 && meta.height === 720 && stdev > 4 });
  }
  const composites = [];
  for (let i = 0; i < files.length; i++) {
    const input = await sharp(files[i]).resize(400, 225).png().toBuffer();
    composites.push({ input, left: (i % 4) * 400, top: Math.floor(i / 4) * 225 });
  }
  await sharp({ create: { width: 1600, height: 900, channels: 3, background: `#${C.page}` } })
    .composite(composites)
    .png()
    .toFile(EDITABLE_MONTAGE);
  return details;
}

async function main() {
  ensureDirs();
  const assets = await extractImages();
  const { files: previewFiles, sourceFragments } = await screenshotHtmlSlides();
  await buildEditablePptx(assets);
  await buildExactVisualPptx(previewFiles);
  const validation = await validateEditable(sourceFragments);
  const pngInspection = await inspectPngs(previewFiles);
  const editablePreviewFiles = await renderEditablePptx();
  const editablePngInspection = await inspectEditablePngs(editablePreviewFiles);
  const summary = {
    editablePptx: EDITABLE_PPTX,
    exactVisualPptx: EXACT_VISUAL_PPTX,
    previewDir: PREVIEW_DIR,
    montage: MONTAGE,
    editablePreviewDir: EDITABLE_PREVIEW_DIR,
    editableMontage: EDITABLE_MONTAGE,
    previews: previewFiles,
    editablePreviews: editablePreviewFiles,
    validation,
    pngInspection: {
      count: pngInspection.length,
      allOk: pngInspection.every((d) => d.ok),
      details: pngInspection,
    },
    editablePngInspection: {
      count: editablePngInspection.length,
      allOk: editablePngInspection.every((d) => d.ok),
      details: editablePngInspection,
    },
    assets: {
      cover: assets.coverPath,
      avatars: assets.avatarPaths.length,
    },
  };
  fs.writeFileSync(path.join(OUT_DIR, "build_summary.json"), JSON.stringify(summary, null, 2), "utf8");
  console.log(JSON.stringify(summary, null, 2));
}

main().catch((err) => {
  console.error(err);
  process.exit(1);
});
