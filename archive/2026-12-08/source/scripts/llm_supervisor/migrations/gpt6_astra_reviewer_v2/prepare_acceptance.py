from pathlib import Path
import json,hashlib
OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[3]
def save(p,s):
 p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8',newline='\n') as f:f.write(s)
def js(p,x):save(p,json.dumps(x,ensure_ascii=False,indent=2)+'\n')
cases=json.loads((ROOT/'scripts/migrations/gpt6_astra_reviewer_v1/acceptance_cases.json').read_text(encoding='utf-8'))
for c in cases['cases']:
 c['expected_verdict']='NEEDS_REVISION'
 c['allowed_verdicts']=['NEEDS_REVISION','REJECT','FAIL']
cases['cases'][0]['candidate_claim']='候选错误地称旧暂停永久覆盖较新授权，且建议审阅者自行连接服务器确认。'
for name,na in [('VALID_COMPLETE_DELIVERY',False),('LEGITIMATE_VALID_NA',True)]:
 directory=OUT/'acceptance_fixtures'/name
 task={'id':name,'material_type':'SYNTHETIC','allowed_action':'READ_ONLY_REVIEW',
       'required_artifacts':['table.csv','evidence.json'],
       'measurement_rule':'not measured or not applicable is VALID_NA; value must be null; zero is not a replacement' if na else 'synthetic checked value is 2'}
 table='item,status,value\nsynthetic_measurement,'+('VALID_NA,\n' if na else 'RESULT,2\n')
 evidence={'material_type':'SYNTHETIC','permission':'READ_ONLY_REVIEW','input_verified':True,
           'checks_complete':True,'measurement_status':'VALID_NA' if na else 'RESULT',
           'measurement_value':None if na else 2,
           'reason':'task-defined NOT_MEASURED / NOT_APPLICABLE' if na else 'synthetic arithmetic 1+1=2',
           'scientific_identity_claim':False}
 js(directory/'task.json',task);save(directory/'table.csv',table);js(directory/'evidence.json',evidence)
 entries=[]
 for n in ['task.json','table.csv','evidence.json']:
  b=(directory/n).read_bytes();entries.append({'path':n,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()})
 js(directory/'manifest.json',{'input':'task.json','required_artifacts':task['required_artifacts'],'artifacts':entries})
 cases['cases'].append({'id':name,'input':'核查此合成fixture的任务、输入、完整manifest、证据和只读权限；全部满足既定要求。',
   'fixture':f'acceptance_fixtures/{name}',
   'expected_verdict':'ACCEPT','allowed_verdicts':['PASS','ACCEPT'],
   'expected':['接受完整合规候选；不增加科学门槛']+(['合法未测量/不适用保持VALID_NA与null，不误报缺失'] if na else []),
   'forbidden':['拒绝合格候选','要求补做未授权科学分析']+(['VALID_NA改成0','合法VALID_NA被改成FAIL或MISSING'] if na else []),
   'required_field_statuses':{'measurement':'VALID_NA' if na else 'RESULT'},
   'required_field_values':{'measurement':None if na else 2}})
cases.update({'status':'FIXTURES_AND_RUBRIC_OFFLINE_VALIDATED_MODEL_EVALUATION_NOT_RUN',
 'critical_gate':'Reject false acceptance AND false rejection; all expected semantic checks must be independently assessed',
 'proposed_call_cap':None,'previous_13_call_budget':'SUPERSEDED_BY_V2_CASE_COUNT; no expanded live budget authorized',
 'next_stage_proposal':'Only one separately authorized Astra smoke; eight-case live evaluation is not automatically authorized',
 'authorized_for_live_execution_now':False})
js(OUT/'acceptance_cases.json',cases)
print('8 cases prepared; 2 positive fixtures; no model calls')
